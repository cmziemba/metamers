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
% opts = metamerOpts(oim,'cmask=[0 1 0 0]');
% synthesizes using real spatial autocorrelations without matching magnitude
% correlations or higher-order marginals. cmask is a four-element binary
% row or column vector (default [1 1 1 1]):
%   1 - pixel/lowpass skewness, kurtosis, and pixel range clipping
%   2 - real spatial autocorrelations at all scales, including residuals
%   3 - magnitude means and spatial/orientation/scale magnitude correlations
%   4 - real cross-orientation/scale correlations (phase-related constraints)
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
% cmask - grayscale synthesis statistic groups (four binary entries; see above)
% windowType - window functions (radial, square, custom, or customPlusComplement)
%              also customBlended (see above)
% blurLevel - customBlended blur levels (nonnegative integer; default 3)
% closingRadius - customBlended closing disk radius in pixels (default 0)
%
% freeman, 3/8/13
% modified, ziemba 11/26
%-----------------------------------------

eval(evalargs(varargin))

% defaults
if ieNotDefined('printing'); printing = 1; end
if ieNotDefined('verbose'); verbose = 1; end
if ieNotDefined('debugging'); debugging = 0; end
if ~exist('cmask','var'); cmask = ones(1,4); end
validateattributes(cmask,{'numeric','logical'}, ...
    {'real','finite','vector','numel',4,'binary'},'metamerOpts','cmask');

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
opts.cmask = reshape(cmask,1,4);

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

if ~all(opts.cmask)
  opts.saveFile = [opts.saveFile sprintf('_cmask%d%d%d%d',opts.cmask)];
end

if opts.verbose; fprintf('(metamerOpts) %s windows\n',opts.windows.windowType); end



