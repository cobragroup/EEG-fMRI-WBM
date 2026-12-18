% build_mex.m — compile the C inner loop of the model (wbm_inner_loop.c) for this machine.
% The simulations of the paper used this source with WBM_N_WORKERS 1, compiled on Linux x86-64
% (GCC 8.5, MATLAB R2024a) with the flags below; this build reproduces the paper runs bit by bit
% on that machine (tests/test_model.m). -march=native ties the binary to
% the CPU family, so results on another machine agree to floating-point accuracy, not bit by bit.
here = fileparts(mfilename('fullpath'));
mex('-O', '-outdir', here, 'CFLAGS=$CFLAGS -O3 -march=native -mavx2 -mfma -pthread', ...
    fullfile(here, 'wbm_inner_loop.c'));
fprintf('built %s\n', fullfile(here, ['wbm_inner_loop.' mexext]));
