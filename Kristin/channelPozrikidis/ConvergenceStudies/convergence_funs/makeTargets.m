function tgt = makeTargets(p)

% Defines coordinates of target points for MRS

% Inputs
% p: parameter structure

% Outputs
% tgt = [x_vals, y_vals] target point coordinates

% Options for where to place target points
%     'grid': grid with Nx1 x-coords and Nx2 y-coords
%     'outlet': at the outlet of the channel but slightly inside to avoid
%               errors from blobs exactly on the rightmost boundary
%     'midline': vertical line placed at the center of the channel

switch p.targetType
    case 'grid'
        Nx1 = floor(2*pi*p.Nx2);
        xg = linspace(p.xmin, p.xmax, Nx1);
        yg = linspace(p.ymin, p.ymax, p.Nx2);
        [Xg, Yg] = ndgrid(xg, yg);
        tgt = [Xg(:), Yg(:)];
    case 'outlet'
        yg = linspace(p.ymin, p.ymax, p.N_tgt);
        tgt = [(p.xmax - p.buffer)*ones(size(yg)), yg];
    case 'midline'
        yg = linspace(p.ymin, p.ymax, p.N_tgt);
        tgt = [p.xm*ones(size(yg)), yg];
end

end