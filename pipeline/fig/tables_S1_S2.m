% tables_S1_S2.m — supplementary tables from the data.
%   Table S1: the 27 free parameters with bounds and fitted values (data/model/modelCfg.mat).
%   Table S2: the 41 modelled AAL areas (data/atlas/AAL90_labels.mat, AAL_PICKS in config.m).
% Writes the table bodies (rows between \midrule and \bottomrule) in the paper's LaTeX format:
%   results/tables/table_S1_parameters.tex, results/tables/table_S2_areas.tex
% tests/compare_tables.py compares them row by row with the supplementary LaTeX source.
clearvars; close all;
run(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'config.m'))

%% Table S1
s = load(fullfile(MODEL_DIR, 'modelCfg.mat')); c = s.modelCfg;
% code name -> LaTeX symbol, description (text of the paper)
P = {
 'gLoc',        '$g_\text{loc}$',            'Global scaling of local synaptic connections'
 'gCHLocE',     '$g^\text{PYR}_\text{ch}$',  'Heterogeneity scaling for PYR self-excitation'
 'gCHLocPV',    '$g^\text{PV}_\text{ch}$',   'Heterogeneity scaling for PV output'
 'gCHLocSST',   '$g^\text{SST}_\text{ch}$',  'Heterogeneity scaling for SST output'
 'gNet',        '$g_\text{net}$',            'Scaling of inter-areal network input'
 'IntASlope',   '$f_\text{sig}$',            'Slope of FF/FB sigmoid function'
 'IntAOffset',  '$o_\text{sig}$',            'Offset of FF/FB sigmoid function'
 'DMat',        '$d$',                       'Delay matrix scaling'
 'tauE',        '$\tau_{\text{PYR}}$',       'Time constant for PYR populations'
 'tauPV',       '$\tau_{\text{PV}}$',        'Time constant for PV populations'
 'tauSST',      '$\tau_{\text{SST}}$',       'Time constant for SST populations'
 'tauVIP',      '$\tau_{\text{VIP}}$',       'Time constant for VIP populations'
 'sigma',       '$\sigma$',                  'Noise amplitude'
 'gTh',         '$g_\text{th}$',             'Baseline thalamic input strength'
 'gTh_CH',      '$g^\text{ch}_\text{th}$',   'Gradient scaling of thalamic input across cortex'
 'FFE',         '$w^\text{PYR}_\text{FF}$',  'FF input weight to PYR populations'
 'FFPV',        '$w^\text{PV}_\text{FF}$',   'FF input weight to PV populations'
 'FFSST',       '$w^\text{SST}_\text{FF}$',  'FF input weight to SST populations'
 'FFVIP',       '$w^\text{VIP}_\text{FF}$',  'FF input weight to VIP populations'
 'FFSI',        '$w^\text{SI}_\text{FF}$',   'FF input weight, superficial/deep layer ratio'
 'FBE',         '$w^\text{PYR}_\text{FB}$',  'FB input weight to PYR populations'
 'FBPV',        '$w^\text{PV}_\text{FB}$',   'FB input weight to PV populations'
 'FBSST',       '$w^\text{SST}_\text{FB}$',  'FB input weight to SST populations'
 'FBVIP',       '$w^\text{VIP}_\text{FB}$',  'FB input weight to VIP populations'
 'FBSI',        '$w^\text{SI}_\text{FB}$',   'FB input weight, superficial/deep layer ratio'
 'transSlope',  '$k$',                       'Slope of firing rate transfer function $\Phi(x)$'
 'transThresh', '$l$',                       'Offset of firing rate transfer function $\Phi(x)$'
};
assert(isequal(P(:,1)', c.fitParamNames), 'parameter order differs from modelCfg.fitParamNames');
fid = fopen(fullfile(TABLES_DIR, 'table_S1_parameters.tex'), 'w');
for i = 1:size(P,1)
    v = c.fitParams(i);
    if startsWith(P{i,1}, 'tau'), vs = sprintf('%.4f', v); else, vs = sprintf('%.2f', v); end
    fprintf(fid, '%s & %g & %g & %s & %s \\\\\n', P{i,2}, c.fitParamBounds(1,i), c.fitParamBounds(2,i), vs, P{i,3});
end
fclose(fid);

%% Table S2
L = load(fullfile(ATLAS_DIR, 'AAL90_labels.mat')); lab = L.AAL90_labels(AAL_PICKS);
assert(isequal(lab(:), c.AreaNames(:)), 'AAL_PICKS labels differ from modelCfg.AreaNames');
names = containers.Map({ ...
 'Precentral_L','Frontal_Sup_L','Frontal_Sup_Orb_L','Frontal_Mid_L','Frontal_Mid_Orb_L', ...
 'Frontal_Inf_Oper_L','Frontal_Inf_Tri_L','Frontal_Inf_Orb_L','Rolandic_Oper_L','Supp_Motor_Area_L', ...
 'Olfactory_L','Frontal_Sup_Medial_L','Frontal_Med_Orb_L','Rectus_L','Insula_L','Cingulum_Ant_L', ...
 'Cingulum_Mid_L','Cingulum_Post_L','Hippocampus_L','ParaHippocampal_L','Amygdala_L','Calcarine_L', ...
 'Cuneus_L','Lingual_L','Occipital_Sup_L','Occipital_Mid_L','Occipital_Inf_L','Fusiform_L', ...
 'Postcentral_L','Parietal_Sup_L','Parietal_Inf_L','SupraMarginal_L','Angular_L','Precuneus_L', ...
 'Paracentral_Lobule_L','Heschl_L','Temporal_Sup_L','Temporal_Pole_Sup_L','Temporal_Mid_L', ...
 'Temporal_Pole_Mid_L','Temporal_Inf_L'}, { ...
 'Precentral gyrus','Superior frontal gyrus, dorsolateral','Superior frontal gyrus, orbital part', ...
 'Middle frontal gyrus','Middle frontal gyrus, orbital part','Inferior frontal gyrus, opercular part', ...
 'Inferior frontal gyrus, triangular part','Inferior frontal gyrus, orbital part','Rolandic operculum', ...
 'Supplementary motor area','Olfactory cortex','Superior frontal gyrus, medial', ...
 'Superior frontal gyrus, medial orbital','Gyrus rectus','Insula','Anterior cingulate gyrus', ...
 'Middle cingulate gyrus','Posterior cingulate gyrus','Hippocampus','Parahippocampal gyrus','Amygdala', ...
 'Calcarine fissure and surrounding cortex','Cuneus','Lingual gyrus','Superior occipital gyrus', ...
 'Middle occipital gyrus','Inferior occipital gyrus','Fusiform gyrus','Postcentral gyrus', ...
 'Superior parietal gyrus','Inferior parietal gyrus','Supramarginal gyrus','Angular gyrus','Precuneus', ...
 'Paracentral lobule','Heschl gyrus','Superior temporal gyrus','Temporal pole, superior temporal gyrus', ...
 'Middle temporal gyrus','Temporal pole, middle temporal gyrus','Inferior temporal gyrus'});
fid = fopen(fullfile(TABLES_DIR, 'table_S2_areas.tex'), 'w');
for i = 1:numel(lab)
    fprintf(fid, '%d & %s & %s \\\\\n', i, names(char(lab(i))), strrep(char(lab(i)), '_', '\_'));
end
fclose(fid);
fprintf('Saved %s and %s\n', fullfile(TABLES_DIR, 'table_S1_parameters.tex'), fullfile(TABLES_DIR, 'table_S2_areas.tex'));
