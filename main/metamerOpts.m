function opts = metamerOpts(oim,varargin)

%
%-----------------------------------------
% opts = metamerOpts(varagin)
%
% generates a structure of parameters for 
% metamer analysis and synthesis 
% (see metamerAnalysis.m and metamerSynthesis.m)
%
% oim: original image to be used in analysis
% 
% opts: structure containing options
%
% examples:
%
% metamerOpts(oim,'windowType=square','nSquares=[2,2]')
% uses a 2x2 array of square windowing functions
%
% metamerOpts(oim,'windowType=radial','scale=0.75','aspect=1')
% uses radial window functions with 
% size / eccentricity of 0.75
% and a circumferential aspect ratio of 1
%
% opts = metamerOpts(oim,'windowType=custom');
% opts.windows.customWindow = mask;
% uses one user-supplied pooling window; set it before calling mkImMasks.
% mask must be a real numeric or logical matrix matching the image height
% and width, with finite values in [0,1] and at least one positive value.
% Binary masks define hard regions; fractional values define soft weights.
% An all-ones mask pools over the whole image. Windows are smoothed and
% downsampled across pyramid scales; synthesis blends original-image
% information into areas outside the window at each scale.
%
% opts = metamerOpts(oim,'windowType=customPlusComplement');
% opts.windows.customWindow = mask;
% uses two pooling regions: mask and 1-mask. Both regions undergo synthesis.
% The same mask requirements apply, but an all-ones mask is also invalid
% because the complement must have at least one positive value.
% Binary masks define separate regions; fractional values define overlapping
% weighted regions. Both windows are smoothed and downsampled across scales.
%
% opts = metamerOpts(oim,'windowType=customBlended','blurLevel=3');
% opts.windows.customWindow = binaryMask;
% blurs a binary mask and divides it by its peak to create a soft window A.
% Pools over A, 1-A, and blur(double(A == 0),blurLevel). The third window
% constrains the far background to its statistics in the original image;
% a uniform gray input background is needed to encourage uniform gray output.
% blurLevel defaults to 3 and specifies matlabPyrTools downsampling/upsampling
% levels, not Gaussian sigma.
% closingRadius defaults to 0 (no morphological closing). Positive integer
% radii apply disk-based closing to the binary mask before blurring, filling
% holes and bridging gaps/concavities; this requires Image Processing Toolbox.
% The radius is in input-image pixels, not the disk diameter. For roughly
% 512x512 images, closingRadius=100 is a useful starting point for reducing
% preservation of detailed object contours; adjust for object size and shape.
% The three windows are divided by their pointwise sum at every pyramid
% scale before analysis and synthesis.
% The input must contain both zero and one, with enough background/padding
% that A has some exactly-zero pixels after blurring.
%
% foregroundGrid=[nRows nCols] optionally partitions a custom foreground into
% overlapping grid pools (default [1 1], one foreground window). Supported by
% custom, customPlusComplement, and customBlended. For example:
% opts = metamerOpts(oim,'windowType=customBlended','foregroundGrid=[2 2]');
% opts.windows.customWindow = binaryMask;
% The grid fits the nonzero mask bounds AFTER closing but BEFORE blurring;
% blurLevel therefore does not change the grid geometry or cell selection.
% overlap (default 0.5) sets the raised-cosine transition width as a fraction
% of grid-cell spacing; valid values for a foreground grid are [0,1].
% foregroundMinOverlap (default 0.05) discards cells whose mean peak-normalized
% input-mask weight within those bounds is below this threshold. Their tails
% are merged into the nearest retained pool, preserving the foreground sum.
% At least the strongest cell is retained. Set the threshold to 0 to retain
% every nonempty cell. The sum of foreground pools and any complement/third
% window remain the same at every pyramid scale as with foregroundGrid=[1 1].
% Foreground pools precede background pools. mkImMasks returns foregroundIndices,
% complementIndex, backgroundIndex, and foregroundGridInfo (including the
% retained count and each candidate cell's destination pool).
% More pools constrain local image structure; perceptual scrambling is not
% guaranteed to vary monotonically with the requested grid dimensions.
%
% opts = metamerOpts(oim,'cmask=[0 1 0 0]');
% synthesizes using real spatial autocorrelations without matching magnitude
% correlations or higher-order marginals. cmask is a five-element binary
% row or column vector (default [1 1 1 1 0]):
%   1 - pixel/lowpass skewness, kurtosis, and pixel range clipping
%   2 - real spatial autocorrelations at all scales, including residuals
%   3 - magnitude means and spatial/orientation/scale magnitude correlations
%   4 - real cross-orientation/scale correlations (phase-related constraints)
%   5 - oriented-band mean squared magnitudes (energy) only
% Four-element masks are valid input and have a zero appended. Group 3 already
% matches energy; group 5 adds updates only when group 3 is disabled. It adds
% Nor*Nsc targets per region, excluding residuals. Energy is derived from the
% existing magnitude variance and mean without matching either separately.
% Whole-image band energy depends only on the power spectrum.
%
% [0 1 0 0 1] matches real autocorrelations plus band energies. This setting
% approximates matching only the power spectrum within each window, corresponding
% to matching only second-order statistics and creating "V1" metamers as opposed
% to the "V2" metamers of the full model (cmask = [1 1 1 1 0]).
%
% acceleration=[] (default) selects 0.8 when all four original groups are
% enabled, otherwise 0. This is resolved in metamerSynthesis, so editing cmask
% after creating opts also updates the automatic choice. A numeric value
% explicitly overrides the choice; valid values satisfy 0 <= acceleration < 1.
% Acceleration changes the optimizer, not the target statistics.
% Pixel mean/variance matching always remains active, along with reconstruction's
% mean preservation and global residual variance rescaling. These switches
% control explicit updates, not independence between statistics; initialization
% and original-image blending remain unchanged.
%
% metamerOpts('Nsc=3','Nor=3')
% uses only 3 scales and 2 orientations for V1 filters
%
% options:
% printing - output an image after each step (0 or 1)
% verbose - tell you what's going on at each step (0 or 1)
% debugging - show parameter convergence (0 or 1)
% Na - number of positions in V1 stage
% Nsc - number of scales in V1 stage
% Nor - number of orientations in V1 stage
% randState - random seed state (empty to use clock)
% nIters - synthesis iterations
% acceleration - [] for automatic choice; numeric [0,1) overrides it
% cmask - grayscale synthesis statistic groups (four or five binary entries)
% windowType - window functions (radial, square, custom, or customPlusComplement)
%              also customBlended (see above)
% blurLevel - customBlended blur levels (nonnegative integer; default 3)
% closingRadius - customBlended closing disk radius in pixels (default 0)
% foregroundGrid - custom foreground grid [rows columns] (default [1 1])
% foregroundMinOverlap - minimum mean mask overlap per grid cell (default .05)
%
% freeman, 3/8/13
% modified, ziemba 11/26
%-----------------------------------------

eval(evalargs(varargin))

% defaults
if ieNotDefined('printing'); printing = 1; end
if ieNotDefined('verbose'); verbose = 1; end
if ieNotDefined('debugging'); debugging = 0; end
if ~exist('cmask','var'); cmask = [1 1 1 1 0]; end
validateattributes(cmask,{'numeric','logical'}, ...
    {'real','finite','vector','binary'},'metamerOpts','cmask');
if ~ismember(numel(cmask),[4 5])
  error('metamerOpts:cmaskSize','cmask must have four or five entries.');
end
cmask = reshape(cmask,1,[]);
if numel(cmask)==4; cmask = [cmask 0]; end

if ~exist('acceleration','var'); acceleration = []; end
if ~isempty(acceleration)
  validateattributes(acceleration,{'numeric'},{'real','finite','scalar','>=',0,'<',1}, ...
      'metamerOpts','acceleration');
end

if ieNotDefined('Na'); Na = 7; end
if ieNotDefined('Nsc'); Nsc = 4; end
if ieNotDefined('Nor'); Nor = 4; end

if ieNotDefined('outputPath'); outputPath = pwd; end
if ieNotDefined('nIters'); nIters = 50; end

if ieNotDefined('windowType'); windowType = 'radial'; end
if ieNotDefined('aspect'); aspect = 2; end
if ieNotDefined('scale'); scale = 0.5; end
if ieNotDefined('overlap'); overlap = 0.5; end
if ieNotDefined('centerRadPerc'); centerRadPerc = 0.025; end
if ieNotDefined('origin'); origin = []; end

opts.outputPath = outputPath;
opts.nIters = nIters;
opts.printing = printing;
opts.debugging = debugging;
opts.verbose = verbose;
opts.cmask = cmask;
opts.acceleration = acceleration;

opts.szx = size(oim,2);
opts.szy = size(oim,1);

opts.Nsc = Nsc;
opts.Nor = Nor;
opts.maxNa = Na;

if opts.Nsc < 3 || opts.Nsc > 5
  error('(metamerOpts) only 3,4, or 5 scales supported');
end

[pyr0,pind0] = buildSCFpyr(oim(:,:,1),opts.Nsc,opts.Nor-1);

% check to make sure all bands are even
if (any(vector(mod(pind0,2))))
  error('(metamerOpts) model will fail because some bands have odd dimensions');
end

if opts.verbose; fprintf('(metamerOpts) %g scales\n',opts.Nsc); end
if opts.verbose; fprintf('(metamerOpts) %g orientaitons\n',opts.Nor); end
if opts.verbose; fprintf('(metamerOpts) %gx%g neighborhood\n',opts.maxNa,opts.maxNa); end

opts.windows.windowType = windowType;
opts.windows.overlap = overlap;
switch opts.windows.windowType
case 'radial'
  opts.windows.scale = scale;
  opts.windows.aspect = aspect;
  opts.windows.centerRadPerc = centerRadPerc;
  opts.windows.origin = origin;
  if isempty(opts.windows.origin)
    opts.windows.origin = [(opts.szx+1)/2 (opts.szy+1)/2];
  end
  opts.saveFile = sprintf('%gx%g_s%g_a%g_o%g',opts.szx,opts.szy,opts.windows.scale,opts.windows.aspect,opts.windows.overlap);
case 'square'
  opts.windows.nSquares = nSquares;
  opts.saveFile = sprintf('%gx%g_s%gx%g_o%g',opts.szx,opts.szy,opts.windows.nSquares(1),opts.windows.nSquares(2),opts.windows.overlap);
case 'custom'
  opts.saveFile = sprintf('%gx%g_custom',opts.szx,opts.szy);
case 'customPlusComplement'
  opts.saveFile = sprintf('%gx%g_customPlusComplement',opts.szx,opts.szy);
case 'customBlended'
  if ieNotDefined('blurLevel'); blurLevel = 3; end
  if ieNotDefined('closingRadius'); closingRadius = 0; end
  validateattributes(blurLevel,{'numeric'}, ...
      {'real','finite','scalar','integer','nonnegative'},'metamerOpts','blurLevel');
  validateattributes(closingRadius,{'numeric'}, ...
      {'real','finite','scalar','integer','nonnegative'},'metamerOpts','closingRadius');
  opts.windows.blurLevel = blurLevel;
  opts.windows.closingRadius = closingRadius;
  opts.saveFile = sprintf('%gx%g_customBlended_b%g_c%g', ...
      opts.szx,opts.szy,blurLevel,closingRadius);
otherwise
  error('(metamerOpts) invalid window function setting');
end

customTypes = {'custom','customPlusComplement','customBlended'};
if any(strcmp(windowType,customTypes))
  if ~exist('foregroundGrid','var'); foregroundGrid = [1 1]; end
  if ~exist('foregroundMinOverlap','var'); foregroundMinOverlap = 0.05; end
  validateattributes(foregroundGrid,{'numeric'}, ...
      {'real','finite','vector','numel',2,'integer','positive'},'metamerOpts','foregroundGrid');
  validateattributes(foregroundMinOverlap,{'numeric'}, ...
      {'real','finite','scalar','>=',0,'<=',1},'metamerOpts','foregroundMinOverlap');
  opts.windows.foregroundGrid = reshape(foregroundGrid,1,2);
  opts.windows.foregroundMinOverlap = foregroundMinOverlap;
  if any(foregroundGrid>1)
    validateattributes(overlap,{'numeric'}, ...
        {'real','finite','scalar','>=',0,'<=',1},'metamerOpts','overlap');
    opts.saveFile = [opts.saveFile sprintf('_fg%dx%d_ov%g_min%g', ...
        opts.windows.foregroundGrid,overlap,foregroundMinOverlap)];
  end
elseif exist('foregroundGrid','var') || exist('foregroundMinOverlap','var')
  error('metamerOpts:ForegroundGridWindowType', ...
      'foregroundGrid and foregroundMinOverlap apply only to custom window types.');
end

if opts.cmask(5)
  opts.saveFile = [opts.saveFile '_cmask' sprintf('%d',opts.cmask)];
elseif ~all(opts.cmask(1:4))
  opts.saveFile = [opts.saveFile '_cmask' sprintf('%d',opts.cmask(1:4))];
end

if ~isempty(opts.acceleration) && opts.acceleration ~= 0.8*all(opts.cmask(1:4))
  opts.saveFile = [opts.saveFile sprintf('_acc%g',opts.acceleration)];
end

if opts.verbose; fprintf('(metamerOpts) %s windows\n',opts.windows.windowType); end



