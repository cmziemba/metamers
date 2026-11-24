function m = mkImMasks(opts)

%
%-----------------------------------------
% m = mkImMasks(opts)
%
% generates a family of window functions
% for use with metamer analysis and synthesis
% model (see metamerAnalysis.m and metamerSynthesis.m)
%
% opts: parameter vector (see initParams.m)
%
% m: structure containing window functions
%
% freeman, 12/25/2008
%-----------------------------------------

% grab some parameter values
Nsc = opts.Nsc;
Nor = opts.Nor;
maxNa = opts.maxNa;

% build dummy steerable pyramid
[pyr0,pind0] = buildSCFpyr(zeros(opts.szy,opts.szx),Nsc,Nor-1);

% get scales
scales = pind0(2:Nor:end,:);

% make windows at base scale
switch opts.windows.windowType
case 'radial'
    thisSz = scales(1,:);
    m.scale{1}.size = [thisSz(2), thisSz(1)];
    m.scale{1}.maskMat = mkMasksRadial(thisSz,opts.windows,opts.verbose);
case 'square'
    thisSz = scales(1,:);
    m.scale{1}.size = [thisSz(2), thisSz(1)];
    m.scale{1}.maskMat = mkMasksSquare(thisSz,opts.windows,opts.verbose);
case {'custom','customPlusComplement'}
    if ~isfield(opts.windows,'customWindow')
        error('mkImMasks:MissingCustomWindow', ...
            'Set opts.windows.customWindow before calling mkImMasks.');
    end
    window = opts.windows.customWindow;
    validateattributes(window,{'numeric','logical'}, ...
        {'real','finite','2d','size',[opts.szy opts.szx]}, ...
        'mkImMasks','opts.windows.customWindow');
    if any(window(:) < 0 | window(:) > 1)
        error('mkImMasks:InvalidCustomWindowRange', ...
            'opts.windows.customWindow values must be between zero and one.');
    end
    if ~any(window(:) > 0)
        error('mkImMasks:EmptyCustomWindow', ...
            'opts.windows.customWindow must contain at least one positive value.');
    end
    thisSz = scales(1,:);
    m.scale{1}.size = [thisSz(2), thisSz(1)];
    m.scale{1}.maskMat(1,:,:) = double(window);
    if strcmp(opts.windows.windowType,'customPlusComplement')
        if ~any(window(:) < 1)
            error('mkImMasks:EmptyCustomComplement', ...
                'The complement of opts.windows.customWindow must contain at least one positive value.');
        end
        m.scale{1}.maskMat(2,:,:) = 1-double(window);
    end
end
m.scale{1}.nMasks = size(m.scale{1}.maskMat,1);

% preallocate matrices
for insc=2:Nsc+1
    m.scale{insc}.maskMat = zeros(m.scale{1}.nMasks,scales(insc,1),scales(insc,2));
    m.scale{insc}.maskNorm = zeros(scales(insc,1)*scales(insc,2),m.scale{1}.nMasks);
end

% make additional windows using gaussian pyramid
for imask=1:m.scale{1}.nMasks
    tmp = squeeze(m.scale{1}.maskMat(imask,:,:));
    [maskpyr maskpind] = buildGpyr(tmp);
    for insc=2:Nsc+1
        m.scale{insc}.maskMat(imask,:,:) = pyrBand(maskpyr,maskpind,insc)/2^(insc-1);
    end
end

% precompute reformatted windows at all scales
for insc=1:Nsc+1
    m.scale{insc}.nMasks = m.scale{1}.nMasks;
    for imask=1:m.scale{insc}.nMasks
        [indices minBoundBox numNonZero] = findZeros(squeeze(m.scale{insc}.maskMat(imask,:,:)));
        m.scale{insc}.ind(imask,:) = indices;
        m.scale{insc}.sz(imask) = numNonZero;
        m.scale{insc}.Na(imask) = min(minBoundBox,maxNa);
        m.scale{insc}.maskNorm(:,imask) = vector(m.scale{insc}.maskMat(imask,:,:))/sum(vector(m.scale{insc}.maskMat(imask,:,:)));
    end
end

% store indices into scales
if Nsc == 4
m.bandToMaskScale = [1 1 1 1 1 2 2 2 2 3 3 3 3 4 4 4 4 5];
end
if Nsc == 5
    m.bandToMaskScale = [1 1 1 1 1 2 2 2 2 3 3 3 3 4 4 4 4 5 5 5 5 6];
end

