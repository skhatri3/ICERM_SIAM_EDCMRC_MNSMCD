function src = makeSources(p, N)

% Inputs
% p: parameter structure
% N: number of source points

% Outputs
% src = [x_vals, y_vals] source point coordinates Nx2 matrix

ds_x = (p.xmax - p.xmin)/N;
ds_y = (p.ymax - p.ymin)/( ceil((p.ymax - p.ymin)/ds_x));

sx = (p.xmin + ds_x/2:ds_x:p.xmax - ds_x/2)';
sy = (p.ymin + ds_y/2:ds_y:p.ymax - ds_y/2)';
ox = ones(size(sx));  oy = ones(size(sy));

% order: top, bottom, left, right
src.y = [sx, p.ymax*ox; sx, p.ymin*ox; p.xmin*oy, sy; p.xmax*oy, sy];
src.normals = [repmat([0 1],numel(sx),1);  repmat([0 -1],numel(sx),1);
    repmat([-1 0],numel(sy),1); repmat([1 0],numel(sy),1)];
src.wt = [ds_x*ones(size(sx)); ds_x*ones(size(sx)); ds_y*ones(size(sy)); ds_y*ones(size(sy))];

% boundary velocity: Poiseuille at inlet and outlet, zero on walls
pois = -p.G*(sy - p.ymin).*(sy - p.ymax)/2;
src.u = zeros(size(src.y));
src.u(2*numel(sx)+1:end, 1) = [pois; p.chi*pois];

src.idx_perm = find(src.y(:,1) > p.permMin & src.y(:,1) < p.permMax);

end