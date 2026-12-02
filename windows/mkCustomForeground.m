function [foreground,info] = mkCustomForeground(window,reference,grid,overlap,minOverlap)
% Partition a custom foreground into a nonperiodic raised-cosine grid.
% window is the aperture to partition (possibly blurred); reference is the
% mask after any closing, before blurring. Grid bounds and retained-cell
% decisions depend only on reference, keeping them independent of blurLevel.
% Rows/columns specify candidate cells, not a guaranteed number of retained
% pools. Tiny-cell tails merge into the nearest retained cell in grid space.
% The returned foreground sums pointwise to window, including its soft tails.
%
% ziemba, 11/26

validateattributes(window,{'numeric','logical'},{'real','finite','2d','nonnegative'});
validateattributes(reference,{'numeric','logical'}, ...
    {'real','finite','2d','nonnegative','size',size(window)});
validateattributes(grid,{'numeric'}, ...
    {'real','finite','vector','numel',2,'integer','positive'});
validateattributes(minOverlap,{'numeric'},{'real','finite','scalar','>=',0,'<=',1});
grid = reshape(grid,1,2); window = double(window); reference = double(reference);
[rows,cols] = find(reference>0);
if isempty(rows) || ~any(window(:)>0)
    error('mkCustomForeground:EmptyMask','Foreground and reference must be nonempty.');
end
bounds = [min(rows) max(rows) min(cols) max(cols)];
extent = [bounds(2)-bounds(1)+1 bounds(4)-bounds(3)+1];
if any(grid>extent)
    error('mkCustomForeground:GridTooFine', ...
        'Grid dimensions cannot exceed the reference mask bounding-box dimensions.');
end
info = struct('grid',grid,'bounds',bounds,'nCandidates',prod(grid), ...
    'nMasks',1,'retainedCells',1,'cellToPool',1,'meanOverlap',1, ...
    'minOverlap',minOverlap,'mergedForegroundFraction',0);
info.meanOverlap = sum(sum(reference(bounds(1):bounds(2),bounds(3):bounds(4))))/ ...
    (prod(extent)*max(reference(:)));
if all(grid==1)
    foreground = reshape(window,[1 size(window)]);
    return;
end
validateattributes(overlap,{'numeric'},{'real','finite','scalar','>=',0,'<=',1});
r = axisWindows(size(window,1),bounds(1),extent(1),grid(1),overlap);
c = axisWindows(size(window,2),bounds(3),extent(2),grid(2),overlap);
weights = zeros([prod(grid) size(window)]); scores = zeros(prod(grid),1);
reference = reference/max(reference(:));
rr = bounds(1):bounds(2); cc = bounds(3):bounds(4);
for row=1:grid(1)
    for col=1:grid(2)
        index = (row-1)*grid(2)+col;
        g = r(:,row)*c(:,col)';
        core = g(rr,cc);
        scores(index) = sum(sum(core.*reference(rr,cc)))/sum(core(:));
        weights(index,:,:) = g.*window;
    end
end
mass = sum(reshape(weights,prod(grid),[]),2);
keep = scores>=minOverlap & scores>0 & mass>0;
if ~any(keep); [~,strongest]=max(scores); keep(strongest)=true; end
retained = find(keep); n = numel(retained); destination = zeros(prod(grid),1);
destination(retained) = 1:n;
foreground = weights(keep,:,:);
rowIndex = ceil((1:prod(grid))'/grid(2));
colIndex = mod((0:prod(grid)-1)',grid(2))+1;
for index=find(~keep)'
    [~,nearest] = min((rowIndex(retained)-rowIndex(index)).^2 + ...
        (colIndex(retained)-colIndex(index)).^2);
    foreground(nearest,:,:) = foreground(nearest,:,:) + weights(index,:,:);
    destination(index) = nearest;
end
if n==1; foreground = reshape(window,[1 size(window)]); end
info.nMasks = n; info.retainedCells = retained; info.cellToPool = destination;
info.meanOverlap = scores;
info.mergedForegroundFraction = sum(mass(~keep))/sum(mass);
end

function w = axisWindows(axisLength,first,extent,count,overlap)
% First/last cells extend constantly beyond the reference bounds to cover
% blurred tails. Adjacent cells have complementary cosine transitions.
w = ones(axisLength,1);
if count==1; return; end
x = (1:axisLength)'; spacing = extent/count;
edges = first-.5+(1:count-1)*spacing;
if overlap==0
    transitions = double(bsxfun(@ge,x,edges));
else
    t = bsxfun(@minus,x,edges)/(overlap*spacing)+.5;
    t = min(1,max(0,t)); transitions = (1-cos(pi*t))/2;
end
w = [1-transitions(:,1), -diff(transitions,1,2), transitions(:,end)];
end
