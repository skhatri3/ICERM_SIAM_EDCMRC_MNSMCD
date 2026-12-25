clear; close all

addpath('../stokeslets_codes/');
addpath('convergence_funs\');

% Define parameter structure to pass into other functions
params = struct('mu', 1, 'blob', 2, 'chi', 1); % viscosity,
                                               % blob number (1: phi, 2: psi),
                                               % outflow scale
params.G = 4; % flow strength
% Channel geometry
params.L = 3; % length of permeable region
params.H = 1; % radius of channel
params.c = 4*params.H; % length of each non-permeable region
params.xm = params.L/2 + params.c; % midpoint of the channel in x-direction
params.xmin = 0; params.xmax = params.L + 2*params.c;
params.ymin = 0; params.ymax = 2*params.H;
% Permeable region boundaries in x
params.permMin = params.c; params.permMax = params.c + params.L;

% Number of source points
Nvals = [20 40 80];
Nall = [Nvals, 2*Nvals(end)]; % use finer grid for last difference
% blob sizes for loop
epvals = logspace(-4,-1,3);

% Define target points
params.targetType = 'grid'; % options: 'grid', 'midline', 'outlet'
switch params.targetType
    case 'grid'
        params.Nx2 = 80;
end
x = makeTargets(params);

Uall = cell(numel(epvals), numel(Nall)); % cell array for difference computations

% Compute velocities
for k = 1:length(Nvals)
    N = Nvals(k);
    y = makeSources(params, N); % get source points coords
    for j = 1:length(epvals)
        ep = epvals(j);
        params.betaVal = 0.008136682703766*ep - 0.000001993238909; % permeability
        fprintf('N = %d, ep = %g\n', N, ep);
        Uall{j,k} = solveVelocity(params, y, x, ep);
    end
end

% Compute error using successive differences
names = {'Horizontal', 'Vertical'};
norms = {'L2', 'Linf'};
labels = {'L^2', 'L^\infty'};

for comp = 1:2
    for nrm = 1:2
        diffErr = successiveDiff(Uall, comp, norms{nrm});
        figure(2*(comp-1)+nrm); clf
        loglog(epvals, diffErr, 'o-', 'LineWidth', 2);
        xlabel('\epsilon'); ylabel('error');
        title([names{comp} ' velocity ' labels{nrm} ' successive differences']);
        legend(compose('N = %d', Nvals), 'Location', 'best');
        grid on;
    end
end

save('resultData.mat', 'Uall', 'Nall', 'Nvals', 'epvals', 'params')