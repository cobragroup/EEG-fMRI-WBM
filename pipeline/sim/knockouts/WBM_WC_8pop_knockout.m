function [rate, time,eeg,boldReady,Net_I_FB_All,Net_I_FF_All,locIAll_All,CLocPAll] = WBM_WC_8pop_knockout(cfg)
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
CHProxy = cfg.CHProxy; % normalized T1/T2 vector
CHProxyTh = normalize(CHProxy,'range'); % normalized to Th constant input (0-1)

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

if sum( contains( fieldnames( cfg ) , 'noiseInput' ) ) % Noise input
    noiseInput = cfg.noiseInput;
else
    noiseInput = single(randn(length(CHProxy),D));
end

noiseInputAll = double(repelem(noiseInput,size(CLoc,1),1));
noiseInputAll = randn(size(noiseInputAll));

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
    tmpCLoc = gLoc.*CLoc + (CHProxy(c).*gCHLocE.*locCHE)'.*CLoc.*gLoc + (CHProxy(c).*gCHLocPV.*locCHPV)'.*CLoc.*gLoc + (CHProxy(c).*gCHLocSST.*locCHSST)'.*CLoc.*gLoc;
    tmpCLocSignCheck = abs(sign(tmpCLoc) - sign(CLoc)); % Check if the overall changes change signs (inhibitory shouldn't switch to excitatory and vice versa

    tmpCLoc(logical(tmpCLocSignCheck)) = 0; % Set those (flipped sign) connections to zero
    tmpCLoc = tmpCLoc .* cfg.LocConDown;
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
rate = double(zeros(length(cfg.tau_vector),size(cfg.SC,1),D_ds));
eeg = single(zeros(size(rate,[2,3])));
boldReady = single(zeros(size(rate,[2,3])));
r = repmat(r_init,length(CHProxy),1);

aC = 1;
p=1;
FFMatrix = sparse([]);
FBMatrix = sparse([]);

for c = 1:size(DMat,1)^2
    rowIndices = (1:size(CLocPAll,1)) + (c-1)*size(CLocPAll,1);
    colIndices = (1:size(CLocPAll,1)) + (c-1)*size(CLocPAll,1);
    FFMatrix(rowIndices, colIndices) = Net_I_FF_Filt.*SCFFC(aC,p);
    FBMatrix(rowIndices, colIndices) = Net_I_FB_Filt.*SCFBC(aC,p);


    if aC <size(DMat,1)
        aC = aC+1;
    else
        p = p+1;
        aC = 1;
    end
end


% Create the scaling matrix for the delays
size_multiplier =  size(DMat, 1) * size(CLoc, 1);

% Repeat the scaling for broadcasting
scaling_matrix = size_multiplier * ones(size(CLoc, 1), 1);

Net_I_FF_All = [];
Net_I_FB_All = [];
locIAll_All = [];
%% Loop over time samples
for t = 1:D
    rate(:,:,t) = reshape(r,size(CLocPAll,2),size(CLocPAll,3)); % Save rate to rate matrix

    % locIAll = squeeze(sum(bsxfun(@times, CLocPAll, reshape(r, 1, size(r, 1), size(r, 2))), 2)); % Compute local dynamics (postsynaptic potentials) for all areas at once
    locIAll = CLocPAll2D * r;

    locI_eegAll = CLocPAll2D * r.*eegFilterAll; % Compute part of local dynamics contributing to EEG

    locI_eegAll = reshape(locI_eegAll,size(CLocPAll,2),size(CLocPAll,3));


    locIexcAll =CLocPexcAll2D *r; % Compute excitatory part of local dynamics (postsynaptic potentials) for all areas at once

    max_vals = max(t - DMat - 1, 0);

    % If DelIndAll should store each result for p separately,
    % we need to adjust the dimensions accordingly
    DelIndAll = repmat(DelMat, [1, 1, length(CHProxy)]) + bsxfun(@times, scaling_matrix, reshape(max_vals, 1,  size(DMat, 1), length(CHProxy)));
    rateLagTempAll = rate(DelIndAll);

    Net_I_FF = FFMatrix*rateLagTempAll(:);

    Net_I_FF = reshape(Net_I_FF,size(CLoc,1),length(CHProxy),length(CHProxy));
            % Net_I_FF_All2All(:,:,:,t) = Net_I_FF;

    Net_I_FF = squeeze(sum(Net_I_FF,2));

    Net_I_FF = Net_I_FF(:);
Net_I_FF_All(:,t) = Net_I_FF;
    Net_I_FB = FBMatrix*rateLagTempAll(:);

    Net_I_FB = reshape(Net_I_FB,size(CLoc,1),length(CHProxy),length(CHProxy));
        % Net_I_FB_All2All(:,:,:,t) = Net_I_FB;
    Net_I_FB = squeeze(sum(Net_I_FB,2));
    Net_I_FB = Net_I_FB(:);
Net_I_FB_All(:,t) = Net_I_FB;


    u = locIAll + Net_I_FF + Net_I_FB+ Net_I_TH; % Computing total postsynaptic potentials
    u_exc = locIexcAll+Net_I_FF + Net_I_FB+ Net_I_TH; % Computing just excitatory part of postsynaptic potentials
locIAll_All(:,t) = locIAll;
    %%%%% BOLD simulation %%%%%
    boldReady(:,t) = sum(reshape(u_exc,size(CLocPAll,2),size(CLocPAll,3))); % signal serving as BOLD forward model input (sum of excitatory PSPs on all populations

    %%%%%% EEG simulation
    eeg_net = reshape(Net_I_FF + Net_I_FB+ Net_I_TH,size(CLocPAll,2),size(CLocPAll,3)); % Contribution from outer area to visible (dipole) PSP
    eeg(:,t) = eegPop*locI_eegAll + eegPop*eeg_net ; % Local + global PSPs on pyramidal neurons
    %%%%%% EEG simulation

    K = F(u,a,b); % PSP --> Rates operator
    K(isnan(K)) = a/b;

    r = r + dt*(-r + K(:))./tau_all + sqrt(dt)*sigma*noiseInputAll(:,t); % Update rates
r(cfg.popDown) = 0;
    if max(r)>1e5 % Check if simulation is about to explode --> Terminate simulation
        rate = [];
        time = [];
        eeg = [];
        boldReady = [];
        return
    end

end

rate = permute(rate, [2, 1, 3]);
