function paramsOut = collectParamsAllRev(paramsMat,opts,s)
% paramsOut = collectParamsAllRev(paramsMat,opts,s)
%
% Restore the output of collectParamsAll into template parameter structure s.
% The matrix must have the row ordering, block shapes and window-column
% correspondence of collectParamsAll(s,opts). Different source/destination
% masks are allowed when their exported representations are compatible.
% A numeric matrix alone cannot identify its source layout: check options,
% row layouts and the exporter's maskInds before mixing source matrices.
%
% Only exported entries are replaced. Unselected windows and other fields,
% including s.oim, are preserved. Synthesis should use the destination's
% windows and a suitable initialization; this is not a complete model
% reconstruction from a matrix alone.
%
% Corey Ziemba, 07/11/2024, modified from Freeman's collectParams (2009).
% Consolidated with consistent window selection and matrix-column indexing.

% Use the exporter to validate block shapes and determine the same windows.
[expected,~,maskInds] = collectParamsAll(s,opts);
validateattributes(paramsMat,{'numeric'}, ...
    {'real','finite','2d','size',size(expected)},'collectParamsAllRev','paramsMat');
Nsc = opts.Nsc;
Nor = opts.Nor;

s.pixelStats(1:6,maskInds) = paramsMat(1:6,:);
row = 7;
for i = 1:Nsc+1
    s.LPskew.scale{i}(maskInds) = paramsMat(row,:);
    row = row+1;
end
for i = 1:Nsc+1
    s.LPkurt.scale{i}(maskInds) = paramsMat(row,:);
    row = row+1;
end
for i = 1:Nsc*Nor+2
    s.magMeans.band{i}(maskInds) = paramsMat(row,:)';
    row = row+1;
end
for i = 1:Nsc+1
    [s.autoCorrReal.scale{i}.mask,row] = restoreMasks(paramsMat,row,s.autoCorrReal.scale{i}.mask,maskInds);
end
[s.autoCorrReal.vHPR.mask,row] = restoreMasks(paramsMat,row,s.autoCorrReal.vHPR.mask,maskInds);
for i = 1:Nsc
    for k = 1:Nor
        [s.autoCorrMag.scale{i}.ori{k}.mask,row] = restoreMasks( ...
            paramsMat,row,s.autoCorrMag.scale{i}.ori{k}.mask,maskInds);
    end
end
for i = 1:Nsc
    [s.cousinMagCorr.scale{i}.mask,row] = restoreMasks(paramsMat,row,s.cousinMagCorr.scale{i}.mask,maskInds);
end
for i = 1:Nsc+1
    [s.cousinRealCorr.scale{i}.mask,row] = restoreMasks(paramsMat,row,s.cousinRealCorr.scale{i}.mask,maskInds);
end
for i = 1:Nsc+1
    [s.parentRealCorr.scale{i}.mask,row] = restoreMasks(paramsMat,row,s.parentRealCorr.scale{i}.mask,maskInds);
end
for i = 1:Nsc+1
    [s.parentMagCorr.scale{i}.mask,row] = restoreMasks(paramsMat,row,s.parentMagCorr.scale{i}.mask,maskInds);
end
paramsOut = s;
end

function [values,nextRow] = restoreMasks(matrix,row,values,maskInds)
count = numel(values{maskInds(1)});
rows = row:row+count-1;
for column = 1:numel(maskInds)
    mask = maskInds(column);
    values{mask} = reshape(matrix(rows,column),size(values{mask}));
end
nextRow = row+count;
end
