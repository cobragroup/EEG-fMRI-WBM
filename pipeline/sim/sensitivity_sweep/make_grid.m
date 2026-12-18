% make_grid.m — one-at-a-time sensitivity grid around the fitted parameters.
% 27 parameters x 30 values from lower to upper bound (numpy.linspace arithmetic, as in the original
% Python grid, so the values match the simulated ones bit by bit), all other parameters at the
% fitted values; setup k = (param-1)*30 + step, setup 0 = the fitted parameters.
% Writes data/derived/model/grid.mat (theta_grid 811 x 27, param_idx, step_idx, value, names, lb, ub,
% winner), used by the sweep simulations (run_sweep_task.m, run_fresh_task.m) and the figures.
run(fullfile(fileparts(mfilename('fullpath')), '..', '..', '..', 'config.m'))
M = load(fullfile(MODEL_DIR, 'modelCfg.mat')); c = M.modelCfg;
nSteps = 30;
w = c.fitParams(:)'; lb = c.fitParamBounds(1,:); ub = c.fitParamBounds(2,:); P = numel(w);
theta_grid = w; param_idx = 0; step_idx = 0; value = NaN;
for p = 1:P
    v = np_linspace(lb(p), ub(p), nSteps);
    for s = 1:nSteps
        t = w; t(p) = v(s);
        theta_grid(end+1,:) = t; param_idx(end+1) = p; step_idx(end+1) = s; value(end+1) = v(s); %#ok<SAGROW>
    end
end
names = c.fitParamNames; winner = w;
save(fullfile(DERIVED_DIR, 'model', 'grid.mat'), 'theta_grid', 'param_idx', 'step_idx', 'value', 'names', 'lb', 'ub', 'winner', '-v7');
fprintf('%d setups (1 fitted + %d x %d) -> data/derived/model/grid.mat\n', size(theta_grid,1), P, nSteps);

function y = np_linspace(a, b, n)
% numpy.linspace(a, b, n): start + (0:n-1)*step, step = (b-a)/(n-1), last value exactly b
step = (b - a) / (n - 1);
y = (0:n-1) * step + a;
y(end) = b;
end
