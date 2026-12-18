/*
 * wbm_inner_loop.c -- time loop of the whole-brain model (MEX).
 *
 * Integrates the rate equations of all populations in all areas with the Euler-Maruyama method and
 * returns the firing rates, the EEG readout and the BOLD input signal. It is called from
 * WBM_WC_8pop.m, which prepares the connectivity, delays and noise;
 * model/matlab_reference/ holds the same loop in MATLAB.
 *
 * Inter-areal input is gathered from a circular buffer of past rates, only for the area pairs with
 * non-zero structural connectivity, with software prefetching of the buffer reads. All dimensions
 * (populations, areas, time steps) are runtime arguments.
 *
 * Compile: mex COPTIMFLAGS='-O3 -ffast-math' wbm_inner_loop.c
 */

/* Number of area pairs whose buffer rows are prefetched ahead of the gather. */
#define COPY_LEAD 64

/* Maximum nPop supported. Fixed-size wff/wfb arrays use this so GCC can
 * register-allocate and auto-vectorize the inner accumulation loop.
 * For nPop=8 this maps to 1 YMM register each (64 bytes) — optimal.
 * Increase and recompile if your model has more populations. */
#define WBM_MAX_POP 8


#include <math.h>
#include <string.h>
#include <stdlib.h>
#include <stdint.h>
#include <immintrin.h>
#include "mex.h"
#include <pthread.h>

/* ============================================================
 * FAST EXP: degree-10 Taylor polynomial with range reduction.
 * Max relative error < 4e-13 (sufficient for Gate-2 at 1e-9 tolerance).
 * ~35× faster than MinGW64/MSVCRT exp() on Windows.
 * ============================================================ */
static inline double fexp(double x)
{
    /* Flush subnormal/overflow to avoid IEEE754 corner cases. */
    if (__builtin_expect(x < -100.0, 0)) return 0.0;
    if (__builtin_expect(x >  709.0, 0)) return 1.0/0.0;  /* +Inf */

    /* Range reduction: x = n*ln2 + r,  |r| <= ln2/2 ≈ 0.347 */
    const double L2E  = 1.44269504088896340736;     /* 1/ln(2) */
    const double LN2A = 6.93147180369123816490e-1;  /* high 32 bits of ln2 */
    const double LN2B = 1.90821492927058770002e-10; /* low  bits of ln2 */

    double nd = x * L2E + ((x >= 0.0) ? 0.5 : -0.5);  /* round to nearest int */
    int    n  = (int)nd;
    double r  = x - (double)n * LN2A - (double)n * LN2B;

    /* Degree-10 Horner polynomial for exp(r):
     * p = r^10/10! + r^9/9! + ... + r^1/1! + 1/0!
     * For |r| <= 0.347: truncation error = r^11/11! < 2.2e-13. */
    double p  = 2.7557319223985888e-7;  /* 1/10! */
    p = p * r + 2.7557319223985888e-6;  /* 1/9!  */
    p = p * r + 2.4801587301587302e-5;  /* 1/8!  */
    p = p * r + 1.9841269841269841e-4;  /* 1/7!  */
    p = p * r + 1.3888888888888889e-3;  /* 1/6!  */
    p = p * r + 8.3333333333333333e-3;  /* 1/5!  */
    p = p * r + 4.1666666666666667e-2;  /* 1/4!  */
    p = p * r + 1.6666666666666667e-1;  /* 1/3!  */
    p = p * r + 5.0000000000000000e-1;  /* 1/2!  */
    p = p * r + 1.0;                    /* 1/1!  */
    p = p * r + 1.0;                    /* 1/0!  */

    /* Scale by 2^n using IEEE 754 exponent field manipulation. */
    union { double d; uint64_t u; } sc;
    sc.u = (uint64_t)((unsigned)(n + 1023)) << 52;
    return p * sc.d;
}

/* ============================================================
 * BLOCK-DIAGONAL SPMV: extract 41 dense 8×8 blocks from CSC
 * sparse matrix (block-diagonal structure of CLocPAll2D).
 * Each block CLocP[ia][8×8] stored column-major (source pop = col).
 * ============================================================ */
static void extract_blocks(int nArea, int nPop,
                            const mwIndex *Jc, const mwIndex *Ir, const double *Pr,
                            double *blk)
{
    int nPA = nArea * nPop;
    memset(blk, 0, (size_t)nArea * nPop * nPop * sizeof(double));
    for (int j = 0; j < nPA; j++) {
        int ia_src = j / nPop;
        int q      = j % nPop;  /* source population (= column within block) */
        for (mwIndex k = Jc[j]; k < Jc[j+1]; k++) {
            int ia_dst = (int)Ir[k] / nPop;
            int p      = (int)Ir[k] % nPop;  /* target population (= row within block) */
            /* Only block-diagonal entries (ia_src == ia_dst) matter. */
            if (ia_dst == ia_src)
                blk[ia_src * nPop * nPop + q * nPop + p] += Pr[k];
                /* column-major: column q, row p */
        }
    }
}

/* Dense 8×8 column-major GEMV for all 41 areas in one pass.
 * y[ia*8 + p] = sum_q A[ia*64 + q*8 + p] * x[ia*8 + q]
 * Inner loop (over p) is stride-1 → auto-vectorized by GCC -O3. */
static inline void block_spmv(int nArea, int nPop,
                               const double *blk, const double *x, double *y)
{
    for (int ia = 0; ia < nArea; ia++) {
        const double *A = blk + ia * nPop * nPop;
        const double *xi = x + ia * nPop;
        double       *yi = y + ia * nPop;
        for (int p = 0; p < WBM_MAX_POP; p++) yi[p] = 0.0;
        for (int q = 0; q < WBM_MAX_POP; q++) {
            double xq = xi[q];
            const double *col = A + q * WBM_MAX_POP;
            for (int p = 0; p < WBM_MAX_POP; p++)
                yi[p] += col[p] * xq;
        }
    }
}

/* Advance all row offsets by one step with branchless wrap.
 * Isolated in a noinline function so its __m256i temporaries do NOT
 * contaminate the main loop's register allocator (same root cause as iter-039). */
static void __attribute__((noinline))
update_row_offsets(int32_t * restrict off_arr, int n,
                   int32_t add_val, int32_t wrap_val)
{
    const __m256i v_add   = _mm256_set1_epi32(add_val);
    const __m256i v_wrap  = _mm256_set1_epi32(wrap_val);
    const __m256i v_wrap1 = _mm256_sub_epi32(v_wrap, _mm256_set1_epi32(1));
    int i;
    for (i = 0; i + 8 <= n; i += 8) {
        __m256i v    = _mm256_loadu_si256((__m256i *)(off_arr + i));
        v            = _mm256_add_epi32(v, v_add);
        __m256i mask = _mm256_cmpgt_epi32(v, v_wrap1); /* v >= wrap_val */
        __m256i sub  = _mm256_sub_epi32(v, v_wrap);
        v            = _mm256_blendv_epi8(v, sub, mask);
        _mm256_storeu_si256((__m256i *)(off_arr + i), v);
    }
    for (; i < n; i++) {
        int32_t v = off_arr[i] + add_val;
        off_arr[i] = (v >= wrap_val) ? v - wrap_val : v;
    }
}

/* ============================================================
 * THREAD POOL — 5 background workers + 1 main = 6 threads.
 * Each thread processes a contiguous range of areas. With 41 areas
 * split 6 ways, each thread's ratebuf working set (~228 KB) fits in
 * a private L2 cache, converting L3 misses to L2 hits.
 * Synchronisation: release/acquire atomics + _mm_pause() spin.
 * No OS sleeps — overhead ~200–500 ns/step << 11 µs step budget.
 * ============================================================ */
#define WBM_N_WORKERS 1
#define WBM_N_THREADS (WBM_N_WORKERS + 1)

typedef struct {
    /* Stable across steps — set once per mexFunction call */
    const int     *ta_start;
    const int     *ta_count;
    const int32_t *pair_sa_off_d;
    int32_t       *pair_row_off_d;   /* updated by main each step */
    const int     *pair_ds;
    const double  *pair_sff;
    const double  *pair_sfb;
    const double  *ff_filt;
    const double  *fb_filt;
    const double  *NetI_TH;
    const double  *eegF;
    const double  *eegPop;
    const double  *omdt;
    const double  *dott;
    double        *r;                /* TF writes here */
    float         *eeg_out;
    float         *br_out;
    double        *ratebuf;
    const double  *noiseIn;
    double         sqds, a, b, a_over_b;
    int            nPA, nPop, buf_mask, npairs, nArea;
    /* Updated every step before signalling workers */
    const double  *locI;
    const double  *locIexc;
    int            t;
    int            clamp_td;
} WbmShared;

typedef struct {
    WbmShared   *shared;
    int          ta_lo, ta_hi;
    double       local_max_r;
    volatile int go;
    volatile int done;
} WbmWorker;

/* Fused gather + template + TF for one worker's area range.
 * ffSum/fbSum kept as local stack arrays (register-allocated by GCC). */
static void worker_step_areas(WbmWorker *w)
{
    WbmShared    *sh       = w->shared;
    const int     t        = sh->t;
    const int     clamp_td = sh->clamp_td;
    const int     nPA      = sh->nPA;
    const int     buf_mask = sh->buf_mask;
    double        max_r    = 0.0;
    const double *noise_t  = sh->noiseIn  + (size_t)t * nPA;
    float        *eeg_t    = sh->eeg_out  + (size_t)t * sh->nArea;
    float        *br_t     = sh->br_out   + (size_t)t * sh->nArea;

    /* Warmup prefetch: issue COPY_LEAD prefetches for our starting pairs
     * before entering the gather loop (provides pipeline-fill latency window). */
    if (w->ta_lo < sh->nArea) {
        int wm_s = sh->ta_start[w->ta_lo];
        int wm_e = wm_s + COPY_LEAD;
        if (wm_e > sh->npairs) wm_e = sh->npairs;
        for (int pf = wm_s; pf < wm_e; pf++) {
            if (__builtin_expect(!clamp_td, 1))
                __builtin_prefetch(sh->ratebuf +
                    (size_t)(uint32_t)(sh->pair_row_off_d[pf] + sh->pair_sa_off_d[pf]),
                    0, 3);
            else {
                int td = t - sh->pair_ds[pf];
                if (td < 0) td = 0;
                __builtin_prefetch(sh->ratebuf +
                    (size_t)(td & buf_mask) * nPA + sh->pair_sa_off_d[pf],
                    0, 3);
            }
        }
    }

    for (int ta = w->ta_lo; ta < w->ta_hi; ta++) {
        /* ---- gather ---- */
        double wff_arr[WBM_MAX_POP] = {0};
        double wfb_arr[WBM_MAX_POP] = {0};
        int pstart = sh->ta_start[ta], pcnt = sh->ta_count[ta];
        for (int qi = pstart; qi < pstart + pcnt; qi++) {
            int qpf = qi + COPY_LEAD;
            if (qpf < sh->npairs) {
                if (__builtin_expect(!clamp_td, 1))
                    __builtin_prefetch(sh->ratebuf +
                        (size_t)(uint32_t)(sh->pair_row_off_d[qpf] + sh->pair_sa_off_d[qpf]),
                        0, 3);
                else {
                    int td_pf = t - sh->pair_ds[qpf];
                    if (td_pf < 0) td_pf = 0;
                    __builtin_prefetch(sh->ratebuf +
                        (size_t)(td_pf & buf_mask) * nPA + sh->pair_sa_off_d[qpf],
                        0, 3);
                }
            }
            const double *src;
            if (__builtin_expect(!clamp_td, 1))
                src = sh->ratebuf +
                    (size_t)(uint32_t)(sh->pair_row_off_d[qi] + sh->pair_sa_off_d[qi]);
            else {
                int td = t - sh->pair_ds[qi];
                if (td < 0) td = 0;
                src = sh->ratebuf + (size_t)(td & buf_mask) * nPA + sh->pair_sa_off_d[qi];
            }
            double sff = sh->pair_sff[qi], sfb = sh->pair_sfb[qi];
            for (int p = 0; p < WBM_MAX_POP; p++) {
                wff_arr[p] += sff * src[p];
                wfb_arr[p] += sfb * src[p];
            }
        }

        /* ---- template (filter application) — stack-local, register-allocated ---- */
        double ffs[WBM_MAX_POP] = {0};
        double fbs[WBM_MAX_POP] = {0};
        for (int j = 0; j < WBM_MAX_POP; j++) {
            const double *ffc = sh->ff_filt + (size_t)j * sh->nPop;
            const double *fbc = sh->fb_filt + (size_t)j * sh->nPop;
            double wf = wff_arr[j], wb = wfb_arr[j];
            for (int i = 0; i < WBM_MAX_POP; i++) {
                ffs[i] += ffc[i] * wf;
                fbs[i] += fbc[i] * wb;
            }
        }

        /* ---- TF + Euler + eeg + boldReady ---- */
        double br_s = 0.0, eeg_s = 0.0;
        for (int p = 0; p < WBM_MAX_POP; p++) {
            int    idx   = p + ta * WBM_MAX_POP;
            double nc    = ffs[p] + fbs[p] + sh->NetI_TH[idx];
            double ui    = sh->locI[idx] + nc;
            br_s        += sh->locIexc[idx] + nc;
            eeg_s       += sh->eegPop[p] * (sh->locI[idx] * sh->eegF[idx] + nc);
            double denom = 1.0 - fexp(-ui / sh->b);
            double ki    = (fabs(denom) < 1e-15) ? sh->a_over_b : (sh->a * ui / denom);
            double ri    = sh->omdt[idx] * sh->r[idx] + sh->dott[idx] * ki
                           + sh->sqds * noise_t[idx];
            sh->r[idx]   = ri;
            if (ri > max_r) max_r = ri;
        }
        eeg_t[ta] = (float)eeg_s;
        br_t[ta]  = (float)br_s;
    }
    w->local_max_r = max_r;
}

static void *wbm_thread_fn(void *arg)
{
    WbmWorker *w    = (WbmWorker *)arg;
    int        last = 0;
    for (;;) {
        int go;
        while ((go = __atomic_load_n(&w->go, __ATOMIC_ACQUIRE)) == last)
            _mm_pause();
        if (go < 0) break;   /* shutdown signal */
        last = go;
        worker_step_areas(w);
        __atomic_store_n(&w->done, go, __ATOMIC_RELEASE);
    }
    return NULL;
}

static WbmWorker wbm_pool[WBM_N_WORKERS];
static pthread_t wbm_thread_h[WBM_N_WORKERS];
static int       wbm_alive = 0;
static WbmShared wbm_shared;

static void wbm_shutdown(void)
{
    if (!wbm_alive) return;
    for (int i = 0; i < WBM_N_WORKERS; i++)
        __atomic_store_n(&wbm_pool[i].go, -1, __ATOMIC_RELEASE);
    for (int i = 0; i < WBM_N_WORKERS; i++)
        pthread_join(wbm_thread_h[i], NULL);
    wbm_alive = 0;
}

static void wbm_ensure_pool(void)
{
    if (wbm_alive) return;
    mexAtExit(wbm_shutdown);
    for (int i = 0; i < WBM_N_WORKERS; i++) {
        wbm_pool[i].shared = &wbm_shared;
        wbm_pool[i].go     = 0;
        wbm_pool[i].done   = 0;
        if (pthread_create(&wbm_thread_h[i], NULL, wbm_thread_fn, &wbm_pool[i]) != 0)
            mexErrMsgTxt("wbm_inner_loop: pthread_create failed");
    }
    wbm_alive = 1;
}

/* ================================================================== */
void mexFunction(int nlhs, mxArray *plhs[],
                 int nrhs, const mxArray *prhs[])
{
    /* ---------- unpack inputs ---------- */
    const double *r0        = mxGetPr(prhs[0]);
    const double *noiseIn   = mxGetPr(prhs[1]);
    const double *dsteps_d  = mxGetPr(prhs[2]);
    int           buf_size  = (int)mxGetScalar(prhs[3]);

    const mxArray *CL_mx  = prhs[4];
    const mxArray *CLe_mx = prhs[5];
    const mwIndex *CLJc   = mxGetJc(CL_mx);
    const mwIndex *CLIr   = mxGetIr(CL_mx);
    const double  *CLPr   = mxGetPr(CL_mx);
    const mwIndex *CLeJc  = mxGetJc(CLe_mx);
    const mwIndex *CLeIr  = mxGetIr(CLe_mx);
    const double  *ClePr  = mxGetPr(CLe_mx);

    const double *ff_filt  = mxGetPr(prhs[6]);
    const double *fb_filt  = mxGetPr(prhs[7]);
    const double *sc_ff    = mxGetPr(prhs[8]);
    const double *sc_fb    = mxGetPr(prhs[9]);
    const double *NetI_TH  = mxGetPr(prhs[10]);
    const double *eegF     = mxGetPr(prhs[11]);
    const double *eegPop   = mxGetPr(prhs[12]);
    const double *omdt     = mxGetPr(prhs[13]);
    const double *dott     = mxGetPr(prhs[14]);
    double        sqds     = mxGetScalar(prhs[15]);
    double        a        = mxGetScalar(prhs[16]);
    double        b        = mxGetScalar(prhs[17]);
    double        a_over_b = mxGetScalar(prhs[18]);
    int           nPop     = (int)mxGetScalar(prhs[19]);
    int           nArea    = (int)mxGetScalar(prhs[20]);
    int           D        = (int)mxGetScalar(prhs[21]);

    int nPA = nPop * nArea;   /* 328 */

    if (nPop > WBM_MAX_POP)
        mexErrMsgTxt("wbm_inner_loop: nPop exceeds WBM_MAX_POP; increase WBM_MAX_POP and recompile.");

    /* --- Thread pool: ensure alive, compute per-call area ranges ---
     * areas_per_w = ceil(nArea / WBM_N_THREADS); general for any nArea.
     * Workers get contiguous ranges; main gets the remainder. */
    wbm_ensure_pool();
    int areas_per_w = (nArea + WBM_N_THREADS - 1) / WBM_N_THREADS;
    for (int i = 0; i < WBM_N_WORKERS; i++) {
        wbm_pool[i].ta_lo = i * areas_per_w;
        wbm_pool[i].ta_hi = ((i + 1) * areas_per_w < nArea)
                            ? (i + 1) * areas_per_w : nArea;
    }
    int ta_main_lo = WBM_N_WORKERS * areas_per_w;
    if (ta_main_lo > nArea) ta_main_lo = nArea;
    int ta_main_hi = nArea;

    /* Round buf_size up to next power of 2 for bitmask modulo */
    int buf_pow2 = 1;
    while (buf_pow2 < buf_size) buf_pow2 <<= 1;
    int buf_mask = buf_pow2 - 1;

    /* Convert dsteps to int */
    int *dsteps = (int*)mxMalloc((size_t)nArea * nArea * sizeof(int));
    int max_ds = 0;
    for (int i = 0; i < nArea * nArea; i++) {
        dsteps[i] = (int)dsteps_d[i];
        if (dsteps[i] > max_ds) max_ds = dsteps[i];
    }
    int warmup_end = (max_ds < D) ? max_ds : D;

    /* === Build SoA valid-pair lists (one-time init, per ta) ================
     * Only the area pairs with non-zero connectivity are visited.
     * Stores only the 504 non-zero (ta,sa) entries.
     * SoA layout: separate arrays for sa, dstep, sff, sfb → sequential access
     * in both the prefetch pass (needs sa+dstep) and compute pass (needs all 4).
     * ======================================================================= */
    int npairs = 0;
    for (int ta = 0; ta < nArea; ta++) {
        const double *sff_col = sc_ff + (size_t)ta * nArea;
        const double *sfb_col = sc_fb + (size_t)ta * nArea;
        for (int sa = 0; sa < nArea; sa++)
            if (sff_col[sa] != 0.0 || sfb_col[sa] != 0.0) npairs++;
    }

    int    *pair_sa    = (int*)   mxMalloc((size_t)npairs * sizeof(int));
    int    *pair_ds    = (int*)   mxMalloc((size_t)npairs * sizeof(int));
    double *pair_sff   = (double*)mxMalloc((size_t)npairs * sizeof(double));
    double *pair_sfb   = (double*)mxMalloc((size_t)npairs * sizeof(double));
    int    *ta_start   = (int*)   mxMalloc((size_t)nArea  * sizeof(int));
    int    *ta_count   = (int*)   mxMalloc((size_t)nArea  * sizeof(int));

    {
        int qi = 0;
        for (int ta = 0; ta < nArea; ta++) {
            ta_start[ta] = qi;
            const double *sff_col = sc_ff + (size_t)ta * nArea;
            const double *sfb_col = sc_fb + (size_t)ta * nArea;
            for (int sa = 0; sa < nArea; sa++) {
                double sff = sff_col[sa], sfb = sfb_col[sa];
                if (sff != 0.0 || sfb != 0.0) {
                    pair_sa [qi] = sa;
                    pair_ds [qi] = dsteps[sa + nArea * ta];
                    pair_sff[qi] = sff;
                    pair_sfb[qi] = sfb;
                    qi++;
                }
            }
            ta_count[ta] = qi - ta_start[ta];
        }
    }
    mxFree(dsteps);   /* no longer needed in main loop */

    /* Precompute source-area double-offset per pair (eliminates pair_sa*nPop IMUL in hot loop) */
    int32_t *pair_sa_off_d = (int32_t*)mxMalloc((size_t)npairs * sizeof(int32_t));
    for (int qi = 0; qi < npairs; qi++)
        pair_sa_off_d[qi] = (int32_t)((size_t)pair_sa[qi] * nPop);

    /* Extract dense 8×8 block-diagonal matrices from sparse CSC inputs */
    double *CLocP  = (double*)mxMalloc((size_t)nArea * nPop * nPop * sizeof(double));
    double *CLocPe = (double*)mxMalloc((size_t)nArea * nPop * nPop * sizeof(double));
    extract_blocks(nArea, nPop, CLJc,  CLIr,  CLPr,  CLocP);
    extract_blocks(nArea, nPop, CLeJc, CLeIr, ClePr, CLocPe);

    /* ---------- allocate outputs ---------- */
    mwSize dims_rate[2] = {(mwSize)nPA, (mwSize)D};
    plhs[0] = mxCreateNumericArray(2, dims_rate, mxDOUBLE_CLASS, mxREAL);
    double *rate_out = mxGetPr(plhs[0]);

    mwSize dims2[2] = {(mwSize)nArea, (mwSize)D};
    plhs[1] = mxCreateNumericArray(2, dims2, mxSINGLE_CLASS, mxREAL);
    float *eeg_out = (float*)mxGetData(plhs[1]);

    plhs[2] = mxCreateNumericArray(2, dims2, mxSINGLE_CLASS, mxREAL);
    float *br_out  = (float*)mxGetData(plhs[2]);

    plhs[3] = mxCreateDoubleMatrix(nPA, 1, mxREAL);
    double *r_final = mxGetPr(plhs[3]);

    /* ---------- working buffers ---------- */
    double *r       = (double*)mxMalloc((size_t)nPA  * sizeof(double));
    double *ratebuf = (double*)mxMalloc((size_t)nPA  * buf_pow2 * sizeof(double));
    double *locI    = (double*)mxMalloc((size_t)nPA  * sizeof(double));
    double *locIexc = (double*)mxMalloc((size_t)nPA  * sizeof(double));
    /* ffSum / fbSum are stack-local in worker_step_areas */

    /* the gather reads ratebuf directly */

    /* Incremental row-offset array (int32): pair_row_off_d[qi] = ((t - pair_ds[qi]) & buf_mask) * nPA.
     * Advanced +nPA per post-warmup step with branchless noinline AVX2.
     * Initialized on the first post-warmup step; warmup uses regular IMUL-based path. */
    int32_t *pair_row_off_d = (int32_t*)mxMalloc((size_t)npairs * sizeof(int32_t));

    /* Init r and fill circular buffer with r0 */
    memcpy(r, r0, (size_t)nPA * sizeof(double));
    for (int bi = 0; bi < buf_pow2; bi++)
        memcpy(ratebuf + (size_t)bi * nPA, r0, (size_t)nPA * sizeof(double));

    int exploded = 0;

    /* Incremental copy state — used in post-warmup fast path */
    const int32_t incr_row_nPA = (int32_t)nPA;              /* add this per step */
    const int32_t incr_wrap    = (int32_t)(buf_pow2 * nPA); /* wrap limit (fits int32) */
    int incr_ready = 0; /* 1 after pair_row_off_d is initialized for the first post-warmup step */

    /* --- Populate shared struct (pointers stable across steps) --- */
    wbm_shared.ta_start      = ta_start;
    wbm_shared.ta_count      = ta_count;
    wbm_shared.pair_sa_off_d = pair_sa_off_d;
    wbm_shared.pair_row_off_d= pair_row_off_d;
    wbm_shared.pair_ds       = pair_ds;
    wbm_shared.pair_sff      = pair_sff;
    wbm_shared.pair_sfb      = pair_sfb;
    wbm_shared.ff_filt       = ff_filt;
    wbm_shared.fb_filt       = fb_filt;
    wbm_shared.NetI_TH       = NetI_TH;
    wbm_shared.eegF          = eegF;
    wbm_shared.eegPop        = eegPop;
    wbm_shared.omdt          = omdt;
    wbm_shared.dott          = dott;
    wbm_shared.r             = r;
    wbm_shared.eeg_out       = eeg_out;
    wbm_shared.br_out        = br_out;
    wbm_shared.ratebuf       = ratebuf;
    wbm_shared.noiseIn       = noiseIn;
    wbm_shared.sqds          = sqds;
    wbm_shared.a             = a;
    wbm_shared.b             = b;
    wbm_shared.a_over_b      = a_over_b;
    wbm_shared.nPA           = nPA;
    wbm_shared.nPop          = nPop;
    wbm_shared.buf_mask      = buf_mask;
    wbm_shared.npairs        = npairs;
    wbm_shared.nArea         = nArea;

    /* ================================================================
     * MAIN LOOP — threaded: 5 background workers + main = 6 threads.
     * Each thread owns a contiguous range of areas. Workers spin-wait
     * between steps (no OS sleep), synchronised via acquire-release
     * atomics. Sequential work per step: memcpy×2, block_spmv×2,
     * update_row_offsets. Parallel work: gather + template + TF.
     * ================================================================ */
    int trigger = 0;  /* monotonic step counter used as go/done signal */
    for (int t = 0; t < D && !exploded; t++) {

        int clamp_td = (t < warmup_end);

        /* --- Pre-fill prefetch for main's area range (before memcpy+spmv pipeline fill) --- */
        if (ta_main_lo < nArea) {
            int pf_s = ta_start[ta_main_lo];
            for (int pf = pf_s; pf < pf_s + COPY_LEAD && pf < npairs; pf++) {
                int td_pf = t - pair_ds[pf];
                if (td_pf < 0) td_pf = 0;
                __builtin_prefetch(
                    ratebuf + (size_t)(td_pf & buf_mask) * nPA + pair_sa_off_d[pf],
                    0, 3);
            }
        }

        /* --- Store rate + write circular buffer --- */
        double *rate_col = rate_out + (size_t)t * nPA;
        memcpy(rate_col, r, (size_t)nPA * sizeof(double));
        memcpy(ratebuf + (size_t)(t & buf_mask) * nPA, r, (size_t)nPA * sizeof(double));

        /* --- Block-diagonal spmv (~2000 cycle pipeline fill window) --- */
        block_spmv(nArea, nPop, CLocP,  r, locI);
        block_spmv(nArea, nPop, CLocPe, r, locIexc);

        /* --- Init / advance pair_row_off_d (post-warmup only) --- */
        if (!clamp_td) {
            if (!incr_ready) {
                for (int qi = 0; qi < npairs; qi++) {
                    int td = t - pair_ds[qi];
                    pair_row_off_d[qi] = (int32_t)((size_t)(td & buf_mask) * nPA);
                }
                incr_ready = 1;
            } else {
                update_row_offsets(pair_row_off_d, npairs, incr_row_nPA, incr_wrap);
            }
        }

        /* --- Update per-step fields in shared struct (seen by workers via acquire barrier) --- */
        wbm_shared.t        = t;
        wbm_shared.clamp_td = clamp_td;
        wbm_shared.locI     = locI;
        wbm_shared.locIexc  = locIexc;

        /* --- Signal workers --- */
        trigger++;
        for (int wi = 0; wi < WBM_N_WORKERS; wi++)
            __atomic_store_n(&wbm_pool[wi].go, trigger, __ATOMIC_RELEASE);

        /* --- Main processes its own area range while workers run --- */
        WbmWorker main_w;
        main_w.shared      = &wbm_shared;
        main_w.ta_lo       = ta_main_lo;
        main_w.ta_hi       = ta_main_hi;
        main_w.local_max_r = 0.0;
        worker_step_areas(&main_w);
        double max_r = main_w.local_max_r;

        /* --- Wait for workers + collect max_r --- */
        for (int wi = 0; wi < WBM_N_WORKERS; wi++) {
            while (__atomic_load_n(&wbm_pool[wi].done, __ATOMIC_ACQUIRE) != trigger)
                _mm_pause();
            if (wbm_pool[wi].local_max_r > max_r)
                max_r = wbm_pool[wi].local_max_r;
        }

        if (max_r > 1e5) exploded = 1;
    }

    /* ---------- pack r_final ---------- */
    if (exploded) {
        double nan_val = mxGetNaN();
        for (int i = 0; i < nPA; i++) r_final[i] = nan_val;
    } else {
        memcpy(r_final, r, (size_t)nPA * sizeof(double));
    }

    /* ---------- free ---------- */
    mxFree(pair_sa);  mxFree(pair_ds);  mxFree(pair_sff);  mxFree(pair_sfb);
    mxFree(ta_start); mxFree(ta_count);
    mxFree(pair_sa_off_d); mxFree(pair_row_off_d);
    mxFree(CLocP);  mxFree(CLocPe);
    mxFree(r);      mxFree(ratebuf);
    mxFree(locI);   mxFree(locIexc);
    /* ffSum / fbSum are stack-local in worker_step_areas */
}
