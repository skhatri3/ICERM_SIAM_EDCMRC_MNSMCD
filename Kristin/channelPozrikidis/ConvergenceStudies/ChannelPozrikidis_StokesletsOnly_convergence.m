clear
close all 

addpath('../stokeslets_codes'); 

method_for_plots = 'Stokeslets Only (channel with permeable section)';

clear; close all;

addpath('../stokeslets_codes'); 

% Which boundary velocities are aset
set_boundary = 'TBL';
        %'TBL'; % three walls (outlet open)
        %'TBLR'; % four walls 
% Where error is being computed
targetType = 'outlet';
        % 'midline' -- vertical center line of channel
        % 'outlet' -- right-most end of channel
        % 'center point' -- single point in center of channel

% Create directory for saving figures
dformat = datetime; % Put date and time in directory name
dformat.Format = "ddMMMyyyy_'time_h'HH'm'mm's'ss";
directoryName = ['OutletVelocityError_StokesletsOnly_', char(dformat)];
mkdir(directoryName)
currPath = [pwd,'/',directoryName];
format long

%% Parameters
%set Darcy number
Da = 0.3;
%viscosity
mu = 1; 
%choose blob: 1 is phi, 2 is psi
blob_num = 2;
% scale factor for epsilon*ds_y
ep_factor = 0.5;

% Poiseuille flow strength
G = 4;
% chi in PC paper: "dimensionless coeff. determining exit flow rate"
chi = 1;

% Number of source and target points
Nvals = [20 40 80 160 320]; %N = 160; % Number of source points (along top  and bottom boundaries)

% Setting forces and computing velocity
% Channel geometry
L = 3; % length of permeable portion of the channel
H = 1; % radius of the channel
c = 2*H; % extension length of the channel
xmin = 0;
xmax = L + 2*c;
xmid = (L+2*c)/2;
ymin = 0;
ymax = 2*H;
xm = (xmax + xmin)/2;

% Poiseuille flow function for inlet and outlet
pois_fun = @(y) -G*(y - ymin).*(y - ymax)/2;

% Necessary for FB solution
% Use Newton's method to compute eta
eta0 = sqrt(2*Da);
fun = @(n) (Da-H/2)*n*cot(n*H)*cos(n*H) + cos(n*H)/2 - H*n*sin(n*H)/2;
eta = fzero(fun, eta0);

% Define blob size based on wall discretization 
epvals = logspace(-3,-0.2,20);
%ep = ds_y*ep_factor;

% Set up error matrix and initialize figure
uErrorMatrixL2 = zeros(length(Nvals),length(epvals));
vErrorMatrixL2 = uErrorMatrixL2;
uErrorMatrixLinf = uErrorMatrixL2;
vErrorMatrixLinf = uErrorMatrixL2;

% Initialize Plots
fig1 = figure;
hold on;
set(gca, 'FontSize', 17);
xlabel('$\epsilon$', 'FontSize', 18,'Interpreter','latex')
ylabel('Error', 'FontSize', 17)
title('Horizontal Velocity Error (L2), Stokeslets Only, using blob $\psi$',...
    'FontSize', 18,'Interpreter','latex')
hold off;

fig2 = figure;
hold on;
set(gca, 'FontSize', 17);
xlabel('$\epsilon$', 'FontSize', 18,'Interpreter','latex')
ylabel('Error', 'FontSize', 17)
title('Horizontal Velocity Error (Linf), Stokeslets Only, using blob $\psi$',...
    'FontSize', 18,'Interpreter','latex') 
hold off;

fig3 = figure;
hold on;
set(gca, 'FontSize', 17);
xlabel('$x$', 'FontSize', 17,'Interpreter','latex')
ylabel('$y$', 'FontSize', 17,'Interpreter','latex')
title('Exact and computed velocities',...
    'FontSize', 18,'Interpreter','latex') 
hold off;

% Set up error matrix and initialize figure
uErrorMatrixL2 = zeros(length(Nvals),length(epvals));
vErrorMatrixL2 = uErrorMatrixL2;
uErrorMatrixLinf = uErrorMatrixL2;
vErrorMatrixLinf = uErrorMatrixL2;

for k = 1:length(Nvals)
    N = Nvals(k);
    disp(['N=', num2str(N)]);
    % Discretization step
    ds_x = (xmax - xmin)/N;
    ds_y = (ymax - ymin)/( ceil((ymax - ymin)/ds_x));

    uL2error = zeros(1,length(epvals));
    vL2error = zeros(1,length(epvals),1);
    uLinferror = zeros(1,length(epvals));
    vLinferror = zeros(1,length(epvals));

    for j = 1:length(epvals)
        ep1 = epvals(j);
        disp(['epsilon=', num2str(ep1)])
        
        % Discretization of walls
        %tb = top/bottom
        %lr = left/right
        %source point coordinates organized stacked: [top; bottom; left; right]
        stb = xmin+ds_x/2:ds_x:xmax-ds_x/2; stb = stb'; %discretization step of top/bottom walls
        slr = ymin+ds_y/2:ds_y:ymax-ds_y/2; slr = slr'; %discretization step of left/right wall (inlet/outlet)
        
        % Define coordinates on each wall (x-coord,y-coord) (source points)
        y1_top = stb;   y2_top = ymax*ones(size(stb)); % top wall coordinates (y1_top,y2_top)
        y1_bot = stb;   y2_bot = ymin*ones(size(stb)); % bottom wall coordinates (y1_bot,y2_bot)
        y1_left = xmin*ones(size(slr));   y2_left = slr; % left wall coordinates (y1_left,y2_left)
        y1_right = xmax*ones(size(slr));   y2_right = slr; % right wall coordinates (y1_right,y2_right)
        
        %Set boundary velocities
        % No slip at top and bottom
        % (set to 0, although technically unknown in permeable region)
        u1_top_exact = zeros(size(y1_top));
        u2_top_exact = zeros(size(y2_top));
        u1_bot_exact = zeros(size(y1_bot));
        u2_bot_exact = zeros(size(y2_bot));
        % Poiseuille flow at inlet and outlet
        u1_left_exact = pois_fun(y2_left);
        u2_left_exact = zeros(size(slr));
        
        % Analytical velocity in permeable region
        idx_perm = find(c < y1_top & y1_top < L+c);
        u2_top_exact(idx_perm) = -Da*G*sinh(eta*(y1_top(idx_perm)-xmid))/(eta*cosh(eta*L/2));
        u2_bot_exact(idx_perm) = Da*G*sinh(eta*(y1_top(idx_perm)-xmid))/(eta*cosh(eta*L/2));

        % Coordiantes and velocities where forces applied
        if strcmp(set_boundary, 'TBLR')
            y1 = [y1_top; y1_bot; y1_left; y1_right]; %x-coordinates of all boundary points
            y2 = [y2_top; y2_bot; y2_left; y2_right]; %y-coordinates of all boundary points
            u2_right_exact = zeros(size(slr));
            u1_right_exact = chi*pois_fun(y2_left);
            u1_bd_exact = [u1_top_exact; u1_bot_exact; u1_left_exact; u1_right_exact];
            u2_bd_exact = [u2_top_exact; u2_bot_exact; u2_left_exact; u2_right_exact];
            % Define quadrature weights cooresponding to wall coordinates.
            % Currently using midpoint rule.
            % Weights for targets/sources at corners and just outside inlet/outlet are
            % set to ds_y (possibly not correct) but will be divided out so shouldn't cause issues.
        wt = [ds_x*ones(size(y1_top)); ds_x*ones(size(y1_bot)); ds_y*ones(size(y1_left)); ds_y*ones(size(y1_right))];
        elseif strcmp(set_boundary, 'TBL')
            y1 = [y1_top; y1_bot; y1_left]; %x-coordinates of all boundary points
            y2 = [y2_top; y2_bot; y2_left]; %y-coordinates of all boundary points
            u1_bd_exact = [u1_top_exact; u1_bot_exact; u1_left_exact];
            u2_bd_exact = [u2_top_exact; u2_bot_exact; u2_left_exact];
            % Define quadrature weights cooresponding to wall coordinates.
            % Currently using midpoint rule.
            % Weights for targets/sources at corners and just outside inlet/outlet are
            % set to ds_y (possibly not correct) but will be divided out so shouldn't cause issues.
            wt = [ds_x*ones(size(y1_top)); ds_x*ones(size(y1_bot)); ds_y*ones(size(y1_left))];
        end

        %Find forces on boundary due to known velocities
        % All four sides of channel
        f_temp = RegStokeslets2D_velocitytoforce_KK([y1,y2], [y1,y2], [u1_bd_exact, u2_bd_exact], ep1, mu, blob_num,wt);
        f1 = f_temp(:,1); f2 = f_temp(:,2);

        % Find velocities where error will be computed
        if strcmp(targetType, 'midline')
            % Points along center line
            y2_target = linspace(ymin+sqrt(ep1)+0.1,ymax-sqrt(ep1)-0.1,100)';
            y1_target = xm*ones(size(y2_target));
            % Exact velocity from FB paper
        [u1_target_exact, u2_target_exact, p_target_exact] = permeableChannelExact(y1_target, y2_target, Da);
        elseif strcmp(targetType, 'outlet')
            % Points along outlet
            y2_target = linspace(ymin+sqrt(ep1)+0.1,ymax-sqrt(ep1)-0.1,100)';
            y1_target = xmax*ones(size(y2_target));
            % Exact velocity expected from geometry set-up
            u2_target_exact = zeros(size(y2_target));
            u1_target_exact = chi*pois_fun(y2_target);
        elseif strcmp(targetType, 'center point')
            y1_target = 0;
            y2_target = H;
            % Exact velocity from FB paper
        [u1_target_exact, u2_target_exact, p_target_exact] = permeableChannelExact(y1_target, y2_target, Da);
        end
        
        Utarget=RegStokeslets2D_forcetovelocity([y1,y2],[f1,f2],[y1_target,y2_target],ep1,mu, blob_num, wt);
        u1_target=Utarget(:,1); u2_target=Utarget(:,2);


        % Compute errors
        diffu = u1_target_exact-u1_target;
        diffv = u2_target_exact - u2_target;
        uL2error(j) = sqrt(ds_y*sum(diffu.^2))/norm(u1_target_exact,2);
        vL2error(j) = sqrt(ds_x*sum(diffv.^2))/norm(u2_target_exact,2);
        uLinferror(j) = max(max(abs(diffu)))/norm(u1_target_exact,inf);
        vLinferror(j) = max(max(abs(diffv)))/norm(u2_target_exact,inf);

        name = ['N = ' num2str(N)];

        figure(fig1); hold on;
        loglog(epvals, uL2error,'o-', 'LineWidth', 2.5, 'MarkerSize', ...
            10,'DisplayName',name)
        hold off;

        figure(fig2); hold on;
        loglog(epvals,uLinferror,'x--','Linewidth',2.5, 'MarkerSize',10,'DisplayName',name)
        hold off;

        figure(fig3); hold on;
        % Plotting boundary velocities (exact) and midline velocity (computed)
        skip = 2;
        plot(y1,y2,'k.')
        hold on
        quiver(y1(1:skip:end),y2(1:skip:end),u1_bd_exact(1:skip:end),u2_bd_exact(1:skip:end), 0.8,'r','AutoScale','off')
        quiver(y1_target, y2_target, u1_target, u2_target)
        axis equal
    end


end