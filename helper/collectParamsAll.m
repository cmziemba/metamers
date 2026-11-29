function [out,inds,maskInds] = collectParamsAll(params,opts)
% [out,inds,maskInds] = collectParamsAll(params,opts)
%
% Collect an expanded set of local image statistics into a matrix, with
% statistics in rows and pooling windows in columns. inds gives row ranges
% for each group; maskInds identifies the original windows in column order.
% Uses the cropped autoCorrReal/autoCorrMag fields read by synthesis.
%
% As in collectParams, retain windows whose autoCorrRealFull neighborhood
% at scale opts.Nsc has opts.maxNa^2 elements. Retained windows must also
% have matching array shapes within every exported block. Other windows
% are left unchanged by collectParamsAllRev. Request maskInds to inspect
% window selection explicitly; otherwise exclusions produce a warning.
%
% Exports pixel mean/variance/skew/kurtosis/min/max, lowpass moments at all
% scales, magnitude means, real autocorrelations including both residuals,
% magnitude autocorrelations, and cousin/parent correlation matrices.
% Image data, *Full autocorrelations, total moments and varianceHPR are not
% exported. Reconstruction preserves them from a supplied template.
%
% Before mixing exports, verify compatible options, row layouts and window
% correspondence. Pooling masks may differ, but corresponding blocks must
% have the same shapes and meaning. Linear mixtures need not be realizable.
%
% Based on collectParams by Jeremy Freeman (2009/2013), expanded by
% Corey Ziemba (see collectParamsAllRev); consolidated for this toolbox.

Nsc = opts.Nsc;
Nor = opts.Nor;
sizes = cellfun(@numel,params.autoCorrRealFull.scale{Nsc}.mask);
maskInds = find(sizes == opts.maxNa^2);
if isempty(maskInds)
    error('collectParamsAll:NoCompatibleMasks', ...
        'No windows have a full autocorrelation neighborhood at scale opts.Nsc.');
end
if numel(maskInds) < size(params.pixelStats,2) && nargout < 3
    warning('collectParamsAll:ExcludedMasks', ...
        'Some windows were excluded. Request the third output, maskInds, to inspect column correspondence.');
end

out = params.pixelStats(1:6,maskInds);
for i = 1:Nsc+1
    out = [out; params.LPskew.scale{i}(maskInds)];
end
for i = 1:Nsc+1
    out = [out; params.LPkurt.scale{i}(maskInds)];
end
inds.pixelStats = 1:size(out,1);

first = size(out,1)+1;
for i = 1:Nsc*Nor+2
    out = [out; reshape(params.magMeans.band{i}(maskInds),1,[])];
end
inds.magMeans = first:size(out,1);

first = size(out,1)+1;
for i = 1:Nsc+1
    out = appendMasks(out,params.autoCorrReal.scale{i}.mask,maskInds,'autoCorrReal');
end
out = appendMasks(out,params.autoCorrReal.vHPR.mask,maskInds,'autoCorrReal.vHPR');
inds.autoCorrReal = first:size(out,1);

first = size(out,1)+1;
for i = 1:Nsc
    for k = 1:Nor
        out = appendMasks(out,params.autoCorrMag.scale{i}.ori{k}.mask,maskInds,'autoCorrMag');
    end
end
inds.autoCorrMag = first:size(out,1);

first = size(out,1)+1;
for i = 1:Nsc
    out = appendMasks(out,params.cousinMagCorr.scale{i}.mask,maskInds,'cousinMagCorr');
end
inds.cousinMagCorr = first:size(out,1);

first = size(out,1)+1;
for i = 1:Nsc+1
    out = appendMasks(out,params.cousinRealCorr.scale{i}.mask,maskInds,'cousinRealCorr');
end
inds.cousinRealCorr = first:size(out,1);

first = size(out,1)+1;
for i = 1:Nsc+1
    out = appendMasks(out,params.parentRealCorr.scale{i}.mask,maskInds,'parentRealCorr');
end
inds.parentRealCorr = first:size(out,1);

first = size(out,1)+1;
for i = 1:Nsc+1
    out = appendMasks(out,params.parentMagCorr.scale{i}.mask,maskInds,'parentMagCorr');
end
inds.parentMagCorr = first:size(out,1);
end

function out = appendMasks(out,values,maskInds,group)
shape = size(values{maskInds(1)});
block = zeros(numel(values{maskInds(1)}),numel(maskInds));
for column = 1:numel(maskInds)
    value = values{maskInds(column)};
    if ~isequal(size(value),shape)
        error('collectParamsAll:IncompatibleMaskSizes', ...
            'Retained windows have different array shapes in %s; they cannot share matrix rows.',group);
    end
    block(:,column) = value(:);
end
out = [out; block];
end
