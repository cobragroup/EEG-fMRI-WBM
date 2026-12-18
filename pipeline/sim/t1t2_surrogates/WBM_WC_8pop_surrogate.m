function [rate, time,eeg,boldReady] = WBM_WC_8pop_surrogate(cfg)
%%


dt=cfg.dt; % Simulation step
duration=cfg.duration; % Length of simulation in seconds
ds = cfg.ds; % Downsampling factor
t_steps = 0:dt:duration; % Time steps
D = length(t_steps); % Number of time steps
D_ds = length(0:ds*dt:duration)-1; % Downsampled number of time steps
time = 0:ds*dt:(D_ds-1)*ds*dt; % % Downsampled time vector

DMat = cfg.DMat; % Delay matrix

tau_all = cfg.tau_vector; % Time constants for different populations
tau_all = repmat(tau_all,size(DMat,1),1);
gTh_CH = cfg.gTh_CH; % Scalar for cortical hierarchy constant input from thalamus
sigma = cfg.sigma; % Noise level to add to firing rates

gLoc = cfg.gLoc; % Parameter for scaling local connectivity matrix

CLoc = cfg.CLoc; % Local connectivity matrix
CHProxy = cfg.CHProxy; % normalized T1/T2 vector (region count + fallback)
% Site-separated hierarchy maps (surrogate test). Each defaults to cfg.CHProxy,
% so with no override this function is bit-identical to the original model.
if isfield(cfg,'CHProxyE'),   CHProxyE   = cfg.CHProxyE;   else, CHProxyE   = CHProxy; end
if isfield(cfg,'CHProxyPV'),  CHProxyPV  = cfg.CHProxyPV;  else, CHProxyPV  = CHProxy; end
if isfield(cfg,'CHProxySST'), CHProxySST = cfg.CHProxySST; else, CHProxySST = CHProxy; end
if isfield(cfg,'CHProxyThSrc'), CHProxyThSrc = cfg.CHProxyThSrc; else, CHProxyThSrc = CHProxy; end
CHProxyTh = normalize(CHProxyThSrc,'range'); % normalized to Th constant input (0-1)

gCHLocE = cfg.gCHLocE; % Parameter for scaling local changes of pyramidal neurons self excitation
gCHLocPV = cfg.gCHLocPV; % Parameter for scaling local changes of PV interneurons
gCHLocSST = cfg.gCHLocSST;  % Parameter for scaling local changes of SST interneurons
gNet = cfg.gNet; % Global scaling factor
SC = cfg.SC; % Structural connectivity

FFTo = cfg.FFTo; % Feedforward connections target
FFFrom = cfg.FFFrom; % Feedforward connections source

r_init = cfg.r_init; % Initial firing rate
FBTo = cfg.FBTo; % Feedback connections target
FBFrom = cfg.FBFrom; % Feedback connections source
gTh = cfg.gTh; % Constant thamalic input
ThTo = cfg.ThTo; % Population targets of thalamic input
IntASlope = cfg.IntASlope; % Slope of the sigmoid in FF and FB definiton
IntAOffset = cfg.IntAOffset; % Offset of the sigmoid in FF and FB definiton

CHProxyDiff = cfg.CHProxyDiff; % Difference matrix of normalized T1/T2 values
FFC = 1./(1+exp(-IntASlope.*(CHProxyDiff-IntAOffset))); % FF connections definiton
FBC = 1-(1./(1+exp(-IntASlope.*(CHProxyDiff-IntAOffset)))); % FB connections definiton
FFC(logical(eye(size(FFC)))) = 0; % No long range self connections
FBC(logical(eye(size(FBC)))) = 0; % No long range self connections

%%% PSP --> rate transfer function %%%
% transfer functions:
slopeInd = isfield(cfg,'transSlope'); % Check if defined slope parameter of transfer function
threshInd = isfield(cfg,'transThresh'); % Check if defined bias parameter of transfer function

if slopeInd == 0
    a = 1;
else
    a = cfg.transSlope;
end

if threshInd == 0
    b = 1;
else
    b = cfg.transThresh;
end


F = @(x,a,b) a*x./(1 - exp(-x/b)); % Postsynaptic potentials to firing rate tranfer function




% EEG readout: the inputs to the superficial and deep PYR populations (eegPop).
eegFilter = ones(8,1); % readout weight per population (only the PYR rows are read out)
eegFilterAll = repmat(eegFilter,size(SC,1),1);
eegPop =[1 0 0 0 1 0 0 0]; % Definition of population where we assume dipoles

% Noise input: accept pre-generated noise for deterministic replay,
% otherwise generate fresh noise. cfg.noiseInput must be (nAreas*nPops, D).
nNoise = length(CHProxy) * size(CLoc, 1);
if isfield(cfg, 'noiseInput') && size(cfg.noiseInput, 1) == nNoise
    noiseInputAll = double(cfg.noiseInput);
else
    noiseInputAll = randn(nNoise, D);
end

% Local dynamic cortical hierarchy structure
locCHE = [-1 0 0 0 0 0 0 0; % Pyramidal neurons self excitation
    0 0 0 0 0 0 0 0;
    0 0 0 0 0 0 0 0;
    0 0 0 0 0 0 0 0;
    0 0 0 0 -1 0 0 0;
    0 0 0 0 0 0 0 0;
    0 0 0 0 0 0 0 0;
    0 0 0 0 0 0 0 0];

locCHPV = [0 0 0 0 0 0 0 0; % PV interneurons output
    1 1 1 1 1 1 1 1;
    0 0 0 0 0 0 0 0;
    0 0 0 0 0 0 0 0;
    0 0 0 0 0 0 0 0;
    1 1 1 1 1 1 1 1;
    0 0 0 0 0 0 0 0;
    0 0 0 0 0 0 0 0];

locCHSST = [0 0 0 0 0 0 0 0; % SST interneurons output
    0 0 0 0 0 0 0 0;
    -1 -1 -1 -1 -1 -1 -1 -1;
    0 0 0 0 0 0 0 0;
    0 0 0 0 0 0 0 0;
    0 0 0 0 0 0 0 0;
    -1 -1 -1 -1 -1 -1  -1 -1;
    0 0 0 0 0 0 0 0];


% Precomputation of matrices for faster simulation
CLocPAll = []; % Local dynamics matrix for each brain areas
Net_I_TH_All = []; % Constant thalamic input to each brain area
SCFFC = []; % Net input weights of feed-forward connections to each brain area
SCFBC = []; % Net input weights of feed-back connections to each brain area

% set up index matrix for delays:
DelMat = 1:length(CHProxy)*size(CLoc,1);
DelMat = reshape(DelMat,size(CLoc,1),length(CHProxy));
CLocPAll2D = sparse([]);
CLocPexcAll2D =  sparse([]);
for c = 1:length(CHProxy)
    % Combined local dynamics matrix
    tmpCLoc = gLoc.*CLoc + (CHProxyE(c).*gCHLocE.*locCHE)'.*CLoc.*gLoc + (CHProxyPV(c).*gCHLocPV.*locCHPV)'.*CLoc.*gLoc + (CHProxySST(c).*gCHLocSST.*locCHSST)'.*CLoc.*gLoc;
    tmpCLocSignCheck = abs(sign(tmpCLoc) - sign(CLoc)); % Check if the overall changes change signs (inhibitory shouldn't switch to excitatory and vice versa

    tmpCLoc(logical(tmpCLocSignCheck)) = 0; % Set those (flipped sign) connections to zero
    CLocPAll(:,:,c) = tmpCLoc; % Save the final local dynamics matrix for each area

    rowIndices = (1:size(CLocPAll,1)) + (c-1)*size(CLocPAll,1);
    colIndices = (1:size(CLocPAll,1)) + (c-1)*size(CLocPAll,1);
    CLocPAll2D(rowIndices, colIndices) = CLocPAll(:,:,c);
    CLocPexcAll2D(rowIndices, colIndices) = CLocPAll(:,:,c).* double(CLocPAll(:,:,c)>0);


    Net_I_TH_All(:,c) = (gTh+(gTh_CH*CHProxyTh(c)))*ThTo'; % Save local thalamic input for each areas

    SCFFC(:,c) = (SC(c,:).*FFC(c,:))'; % Precompute Net input weights of feed-forward connections to each brain area
    SCFBC(:,c) = (SC(c,:).*FBC(c,:))'; % Precompute Net input weights of feed-back connections to each brain area



end
%
Net_I_FF_Filt = gNet*FFTo'*FFFrom; % Precompute feed-forward population-population weights between areas
Net_I_FB_Filt = gNet*FBTo'*FBFrom; % Precompute feed-back population-population weights between areas
Net_I_TH = Net_I_TH_All(:);
% Predefiniton of time series matrices
r = repmat(r_init,length(CHProxy),1);

% Inter-areal FF and FB input is computed in the MEX loop from the Net_I_FF_Filt and Net_I_FB_Filt
% templates and the SCFFC and SCFBC weights.


% Pre-compute rate update constants (avoid per-step divisions and sqrt)
dt_over_tau    = dt ./ tau_all;          % (nPops*nAreas, 1) — divide once
one_m_dt_tau   = 1 - dt_over_tau;       % coefficient on r
sqrt_dt_sigma  = sqrt(dt) * sigma;       % scalar noise scale

% Create the scaling matrix for the delays
size_multiplier =  size(DMat, 1) * size(CLoc, 1);

% Repeat the scaling for broadcasting
scaling_matrix = size_multiplier * ones(size(CLoc, 1), 1);

% Pre-compute repeated DelMat (constant across timesteps)
DelMatRep = repmat(DelMat, [1, 1, length(CHProxy)]);

% Cache loop-constant sizes to avoid repeated size() calls inside the hot loop
nPop  = size(CLocPAll, 2);   % = 8  (populations)
nArea = size(CLocPAll, 3);   % = 41 (brain areas)
a_over_b = a / b;            % NaN-replacement scalar for transfer function

% Pre-compute steady-state delay base: for t >= max_delay_step, max() clamp is inactive
% DelIndAll = DelMatBase + size_multiplier*t  (one scalar broadcast add per step)
max_delay_step = double(max(DMat(:))) + 1;
DelMatBase = DelMatRep - size_multiplier * reshape(DMat + 1, 1, nArea, nArea);


% Local aliases to speed variable access in hot loop
NetI_TH_vec = Net_I_TH;
Net_I_FF_Filt_local = Net_I_FF_Filt;
Net_I_FB_Filt_local = Net_I_FB_Filt;
SCFFC_local = SCFFC;
SCFBC_local = SCFBC;
CLocPAll2D_local = CLocPAll2D;
CLocPexcAll2D_local = CLocPexcAll2D;
eegPop_local = eegPop;
eegFilterAll_local = eegFilterAll;
one_m_dt_tau_local = one_m_dt_tau;
dt_over_tau_local = dt_over_tau;
sqrt_dt_sigma_local = sqrt_dt_sigma;
a_local = a;
b_local = b;
a_over_b_local = a_over_b;

%% MEX inner loop (replaces interpreted for t=1:D ... end)
buf_size = double(max_delay_step) + 1;
[rate_raw, eeg, boldReady, r_out] = wbm_inner_loop( ...
    r, noiseInputAll, DMat, buf_size, ...
    CLocPAll2D_local, CLocPexcAll2D_local, ...
    Net_I_FF_Filt_local, Net_I_FB_Filt_local, SCFFC_local, SCFBC_local, ...
    NetI_TH_vec, eegFilterAll_local, eegPop_local', one_m_dt_tau_local, dt_over_tau_local, ...
    sqrt_dt_sigma_local, a_local, b_local, a_over_b_local, ...
    double(nPop), double(nArea), double(D));

if isnan(r_out(1))
    rate = []; time = []; eeg = []; boldReady = []; return;
end

rate = permute(reshape(rate_raw, nPop, nArea, D), [2, 1, 3]);
