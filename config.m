% EEG-fMRI-WBM — central configuration (MATLAB mirror of config.py)
% =========================================================================
% Run at the top of every MATLAB script:
%   run(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'config.m'))
%
% Paths are resolved from this file's location, so nothing needs editing.

BASE_DIR      = fileparts(mfilename('fullpath'));
DATA_DIR      = fullfile(BASE_DIR, 'data');
EMPIRICAL_DIR = fullfile(DATA_DIR, 'empirical');   % group-level empirical data
ATLAS_DIR     = fullfile(DATA_DIR, 'atlas');       % AAL90 labels, centroids, distances, Yeo-7
SC_DIR        = fullfile(DATA_DIR, 'sc');          % structural connectivity, tract delays
T1T2_DIR      = fullfile(DATA_DIR, 't1t2');        % T1w/T2w map (HCP Data Use Terms)
MODEL_DIR     = fullfile(DATA_DIR, 'model');       % model configuration and fitted parameters
DERIVED_DIR   = fullfile(DATA_DIR, 'derived');     % reduced simulation outputs read by the figures
RESULT_DIR    = fullfile(BASE_DIR, 'results');     % everything generated (not tracked)
FIGURES_DIR   = fullfile(RESULT_DIR, 'figures');
TABLES_DIR    = fullfile(RESULT_DIR, 'tables');
NUMBERS_DIR   = fullfile(RESULT_DIR, 'numbers');

% BrainNet Viewer (Xia et al. 2013) is not redistributed; download it and
% point BRAINNET_VIEWER to its folder, or unpack it to external/BrainNetViewer.
BRAINNET_DIR = getenv('BRAINNET_VIEWER');
if isempty(BRAINNET_DIR), BRAINNET_DIR = fullfile(BASE_DIR, 'external', 'BrainNetViewer'); end

% Raw simulation outputs: needed only by pipeline/reduce (not distributed).
RAW_DIR = getenv('WBM_RAW_ROOT');

addpath(fullfile(BASE_DIR, 'tools'));
if exist(BRAINNET_DIR, 'dir'), addpath(genpath(BRAINNET_DIR)); end
if ~exist(FIGURES_DIR, 'dir'), mkdir(FIGURES_DIR); end
if ~exist(TABLES_DIR, 'dir'),  mkdir(TABLES_DIR);  end
if ~exist(NUMBERS_DIR, 'dir'), mkdir(NUMBERS_DIR); end

% 41 modelled areas: left-hemisphere AAL90 areas without the subcortical ones
AAL_PICKS = [1:70 79:90]; AAL_PICKS = AAL_PICKS(1:2:end);
SOG_IDX   = 25;   % superior occipital gyrus among the 41 areas (1-based)
