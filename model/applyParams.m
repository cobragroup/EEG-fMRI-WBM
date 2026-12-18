function cfg = applyParams(cfg, x)
% applyParams — apply the 27 model parameters to the default model configuration.
% Same mapping as the fitness function of the genetic-algorithm script that produced the paper's fit.
% Parameter order: modelCfg.fitParamNames in data/model/modelCfg.mat (Table S1).
% cfg must be the DEFAULTS from modelCfgDefaults() (DMat not yet scaled), never the fitted modelCfg.
cfg.gLoc      = x(1);
cfg.gCHLocE   = x(2);
cfg.gCHLocPV  = x(3);
cfg.gCHLocSST = x(4);
cfg.gNet      = x(5);
cfg.IntASlope = x(6);
cfg.IntAOffset= x(7);
cfg.DMat      = floor(cfg.DMat .* x(8));
cfg.gDMat     = x(8);
cfg.tau_vector([1 5]) = x(9);
cfg.tau_vector([2 6]) = x(10);
cfg.tau_vector([3 7]) = x(11);
cfg.tau_vector([4 8]) = x(12);
cfg.sigma     = x(13);
cfg.gTh       = x(14);
cfg.gTh_CH    = x(15);
FFTo = zeros(1,8); FBTo = zeros(1,8);
FFTo([1 5]) = x(16); FFTo([2 6]) = x(17); FFTo([3 7]) = x(18); FFTo([4 8]) = x(19);
FFTo(1:4) = FFTo(1:4).*x(20); FFTo(5:8) = FFTo(5:8).*(1-x(20));
FFTo = FFTo./max(FFTo);
FBTo([1 5]) = x(21); FBTo([2 6]) = x(22); FBTo([3 7]) = x(23); FBTo([4 8]) = x(24);
FBTo(1:4) = FBTo(1:4).*x(25); FBTo(5:8) = FBTo(5:8).*(1-x(25));
FBTo = FBTo./max(FBTo);
cfg.FFTo = FFTo; cfg.FBTo = FBTo; cfg.ThTo = FFTo;   % ThTo follows FFTo, as in the GA
cfg.transSlope  = x(26);
cfg.transThresh = x(27);
end
