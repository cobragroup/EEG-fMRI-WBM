function cfg = surr_cfg(cfg, realRaw, surrRaw, cond)
% Swap the T1w/T2w hierarchy map at one (or all) entry sites of the model.
%
%   cfg      - model config AFTER applyParams (winner parameters applied)
%   realRaw  - 1x41 RAW T1w/T2w values of the real map (AAL90_T1T2(AALPicks))
%   surrRaw  - 1x41 RAW values of the surrogate map (same units as realRaw)
%   cond     - 'real' | 'global' | 'locE' | 'locPV' | 'locSST' | 'th' | 'ffb'
%
% Every map (real or surrogate) goes through the IDENTICAL normalization chain
% as in modelCfgDefaults / the model:
%   local circuits : z-score           (normalize)
%   FF/FB          : z-score -> pairwise difference matrix
%   thalamic input : z-score -> range-normalized inside the model
% Never pass pre-normalized surrogate values.
realRaw = realRaw(:)'; surrRaw = surrRaw(:)';
assert(numel(realRaw)==numel(cfg.CHProxy) && numel(surrRaw)==numel(realRaw), 'map length mismatch');
zr = normalize(realRaw);
zs = normalize(surrRaw);
assert(max(abs(zr - cfg.CHProxy(:)')) < 1e-12, 'realRaw does not reproduce cfg.CHProxy');

switch cond
    case 'real',   E=zr; PV=zr; SST=zr; TH=zr; D=zr;
    case 'global', E=zs; PV=zs; SST=zs; TH=zs; D=zs;
    case 'locE',   E=zs; PV=zr; SST=zr; TH=zr; D=zr;
    case 'locPV',  E=zr; PV=zs; SST=zr; TH=zr; D=zr;
    case 'locSST', E=zr; PV=zr; SST=zs; TH=zr; D=zr;
    case 'th',     E=zr; PV=zr; SST=zr; TH=zs; D=zr;
    case 'ffb',    E=zr; PV=zr; SST=zr; TH=zr; D=zs;
    otherwise, error('unknown condition %s', cond);
end
cfg.CHProxy      = zr;          % fallback / region count — always the real map
cfg.CHProxyE     = E;
cfg.CHProxyPV    = PV;
cfg.CHProxySST   = SST;
cfg.CHProxyThSrc = TH;
cfg.CHProxyDiff  = D - D';      % same construction as modelCfgDefaults (row - column)
cfg.surrCond     = cond;
end
