function modelCfg = modelCfgDefaults()
% modelCfgDefaults — default model configuration (before the 27 fitted parameters are applied).
% Same values as modelCfgDefaults() of the genetic-algorithm script that produced the paper's fit
% (pipeline/sim/ga/WBM_WC_8pop_AAL_ga_28param_1MAD_fitBOLD_EEG_relAlpha.m), built from the
% repository data instead of the subject-level files:
%   group-level empirical data   data/empirical  (BOLD FC, relative alpha)
%   AAL labels                    data/atlas
%   T1w/T2w map                   data/t1t2       (HCP Data Use Terms, see data/t1t2/NOTICE)
%   structural connectivity, delays  data/sc
%   hrf1000, the group EEG spectrum (77 bins x 41 areas, 1-40 Hz) and the group alpha-envelope/BOLD
%   coupling map are taken from data/model/modelCfg.mat, where the GA stored them unchanged.
% Apply the fitted (or any) parameter vector with applyParams(modelCfgDefaults(), theta).
run(fullfile(fileparts(mfilename('fullpath')), '..', 'config.m'))

M = load(fullfile(MODEL_DIR, 'modelCfg.mat')); fitted = M.modelCfg;
hrf1000 = fitted.hrf1000;

AALPicks = AAL_PICKS;
A = load(fullfile(EMPIRICAL_DIR, 'EEG_AlphaPowRelBroad_mean.mat'));
EEG_AlphaPowRelBroad = mean(A.EEG_AlphaPowRelBroad(AALPicks,:),2);
[~,alphaMax_I] = maxk(EEG_AlphaPowRelBroad,5);

B = load(fullfile(EMPIRICAL_DIR, 'BOLD_FC_mean.mat'));
BOLD_FC_mean = B.BOLD_FC_mean(AALPicks,AALPicks);

L = load(fullfile(ATLAS_DIR, 'AAL90_labels.mat'));
AAL90_labels = L.AAL90_labels(AALPicks);

T = load(fullfile(T1T2_DIR, 'AAL90_T1T2.mat'));
AAL90_T1T2 = T.AAL90_T1T2(AALPicks);

D = load(fullfile(SC_DIR, 'dwi_tracts_AAL_delays.mat'));
delaysInterp = D.delaysInterp(AALPicks,AALPicks);

S = load(fullfile(SC_DIR, 'SCmat.mat'));
SCmat = S.SCmat(AALPicks,AALPicks);

EmpCorr_EEGBOLD = fitted.EmpCorr_EEGBOLD;

%% Default parameters of the model
gTh = .01;
gLoc = 8;
IntASlope = 1;
IntAOffset = 0;
gNet = 2;
gCHLocE = .6;
gCHLocPV = .6;
gCHLocSST = .6;

duration = 600;   % simulation duration in seconds
AreaNames = AAL90_labels;
popNames = {'E_sup', 'PV_sup', 'SST_sup', 'VIP_sup', 'E_inf', 'PV_inf', 'SST_inf', 'VIP_inf'};

modelCfg = {};
modelCfg.AreaNames = AreaNames;
modelCfg.alphaMax_I = alphaMax_I;
modelCfg.hrf1000 = hrf1000;
modelCfg.BOLD_FC_mean = BOLD_FC_mean;
% local connectivity matrix
CLoc = [0.006, -0.0144, -0.0029, -0.001, 0, -0.0026, -0.0034, 0;
    0.304, -0.027, -0.00539, -0.00012, 0.03, -0.007, -0.0064, 0;
    0.171, -0.01296, 0, -0.0016, 0, -0.0004, 0, 0;
    0.26, -0.0035, -0.0053, -0.0011, 0, -0.0006, -0.01344, 0;
    0.044, -0.00096, -0.0004, 0, 0.006, -0.01978, -0.004, 0;
    0.104, -0.0089, -0.0002, 0, 0.132, -0.0773, -0.00896, 0;
    0.055, 0, 0, 0, 0.04, -0.0041, 0, -0.0032;
    0, -0.0013, -0.0058, 0, 0, 0, -0.0079, 0];

modelCfg.EEGspectra = fitted.EEGspectra;   % group EEG spectrum, 1 < f < 40 Hz
modelCfg.f = fitted.f;

% synaptic time constants
tauE_sup = 0.003;
tauPV_sup = 0.007;
tauSST_sup = 0.03;
tauVIP_sup = 0.01;

tauE_inf = 0.003;
tauPV_inf = 0.007;
tauSST_inf = 0.03;
tauVIP_inf = 0.01;
tau_vector = [tauE_sup; tauPV_sup; tauSST_sup; tauVIP_sup; tauE_inf; tauPV_inf; tauSST_inf; tauVIP_inf];

units = 8;
dt = 0.001;
ds = 1;
r_init(1:units,1) = 0.01;

modelCfg.CLoc = CLoc;
modelCfg.gLoc = gLoc;
modelCfg.duration = duration;
modelCfg.tau_vector = tau_vector;
modelCfg.dt=dt;
modelCfg.ds=ds;
modelCfg.r_init=r_init;

% Cortical hierarchy proxy (T1w/T2w)
CHProxy = AAL90_T1T2;
CHProxy = normalize(CHProxy);
CHProxyDiff = CHProxy - CHProxy'; % cortical hierarchy difference

% Structural connectivity
SC = (SCmat+SCmat')/2;
SC = SC./max(SC,[],'all');

% Delay matrix
DMat = delaysInterp; % in ms
DMat = round(DMat./1000/dt); % in samples

FFTo = [1 2.5 .2 0 0 0 0 0]; % feedforward targets
FFTo = FFTo./max(FFTo);
FFFrom = [1 0 0 0 0 0 0 0]; % feedforward source [E_sup; PV_sup; SST_sup; VIP_sup; E_inf; PV_inf; SST_inf; VIP_inf]
FBTo = [1 1 .5 2.5 1 1 .5 2.5]; % feedback targets
FBTo = FBTo./max(FBTo);
FBFrom = [0 0 0 0 1 0 0 0]; % feedback source
ThTo = [1 2.5 .2 0 0 0 0 0]; % thalamic input targets
ThTo = ThTo./max(ThTo);

modelCfg.CHProxy=CHProxy;
modelCfg.CHProxyDiff=CHProxyDiff;
modelCfg.SC = SC;
modelCfg.FFTo=FFTo;
modelCfg.FFFrom=FFFrom;
modelCfg.FBTo=FBTo;
modelCfg.FBFrom=FBFrom;
modelCfg.ThTo=ThTo;
modelCfg.gTh=gTh;
modelCfg.gTH_CH=0;
modelCfg.sigma=0.1;
modelCfg.DMat = DMat;
modelCfg.popNames = popNames;
modelCfg.AALPicks = AALPicks;
modelCfg.IntASlope = IntASlope;
modelCfg.IntAOffset = IntAOffset;
modelCfg.gNet = gNet;
modelCfg.gCHLocE = gCHLocE;
modelCfg.gCHLocPV = gCHLocPV;
modelCfg.gCHLocSST = gCHLocSST;
modelCfg.EmpCorr_EEGBOLD = EmpCorr_EEGBOLD;
end
