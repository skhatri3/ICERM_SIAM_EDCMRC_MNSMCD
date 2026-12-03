%% 2D Channel using Pozrikidis geometry with permeable portion of length L, flow pics and rates

% Channel set-up based off of Example 3 of Cortez, Fluids 2021
% Channel has prescribed parabolic inflow on left, solid walls on top and
% bottom, and an open outlet on the right.

% Channel with transmural pressure boundary condition: Using this set-up to better understand the
% convergence behavior of the Stokeslets in the 2D, permeable, channel problem.

% Looking at channel with stokeslets only, finding
% relationship between ds and epsilon using L2 and Linf errors.
% Later will apply ideas using MRS+SD

% Solve for pressure using finite differences and the appropriate BCs.
% Run refinement on stokeslets pressure

% Modified by Kurianski for Pozrikidis channel Nov. 2026 and Dec. 2026

clear; close all;

addpath('../stokeslets_codes'); 

% Create directory for saving figures
dformat = datetime; % Put date and time in directory name
dformat.Format = "ddMMMyyyy_'time_h'HH'm'mm's'ss";
directoryName = ['OutletVelocityError_StokesletsOnly_', char(dformat)];
mkdir(directoryName)
currPath = [pwd,'/',directoryName];
format long

%% Parameters to set 

% setting the viscosity
mu = 1; 
% Darcy number
Da = 0.3;

% number of points on boundary where velocity is set and force is computed 
Nvals = [20 40 80 160 320];

%blob choice (1 is phi and 2 is psi)
blob = 2;

% constant determining inflow velocity profile
G = 4;
% Scaled velocity profile at outlet
chi = 1;
 
% channel set-up
L = 3;                            % length of permeable region
c = 2;                            % length of solid region on half of channel
H = 1;                            % radius of channel
xmin = 0;
xmax = xmin + L + 2*c;
ymin = 0;
ymax = ymin + 2*H;
Ly = ymax - ymin;          % height of channel
Lx = xmax - xmin;          % length of channel
xm = (xmax + xmin)/2;  % midpoint of channel
perm_min = c;               % start of permeable part
perm_max = L + c;        % end of permeable part

% Use Newton's method to compute eta eigenvalue
fun = @(lam) (Da-H/2)*lam*cot(lam*H)*cos(lam*H) + cos(lam*H)/2 - H*lam*sin(lam*H)/2;
eta0 = sqrt(2*Da);
eta = fzero(fun, eta0);

% define the function g(y) from the notes for FD method
g=@(y) (Da - H/2)*cot(eta*H)*sin(eta*(y-H)) + (y-H)/2.*cos(eta*(y-H));
% define coefficients found when deriving pressure and imposing continuity
c1 = -G/(eta*cosh(eta*L/2)*cos(eta*H));
bL = G*(c + tanh(eta*L/2)/eta);
bR = G*xmax - bL;


% Initialize Plots
fig1 = figure;
hold on;
set(gca, 'FontSize', 17);
xlabel('$\epsilon$', 'FontSize', 18,'Interpreter','latex')
ylabel('Error', 'FontSize', 17)
title('Pressure Error (L2), Stokeslets Only, using blob $\psi$',...
    'FontSize', 18,'Interpreter','latex')
hold off;


fig2 = figure;
hold on;
set(gca, 'FontSize', 17);
xlabel('$\epsilon$', 'FontSize', 18,'Interpreter','latex')
ylabel('Error', 'FontSize', 17)
title('Pressure Error (Linf), Stokeslets Only, using blob $\psi$',...
    'FontSize', 18,'Interpreter','latex') 
hold off;

% Epsilon values
epvals = logspace(-3,-0.1,20);

% Set up error matrix and initialize figure
pErrorMatrixL2 = zeros(length(Nvals),length(epvals));
pErrorMatrixLinf = pErrorMatrixL2;

%
for k = 1:length(Nvals)
    N = Nvals(k);
    disp(['N=', num2str(N)]);
    %discretization of channel
    %ds = (ymax-ymin)/N; % change later so that ds_x and ds_y are different
    ds_x = (xmax - xmin)/N;
    ds_y = (ymax - ymin)/( ceil((ymax - ymin)/ds_x));
    
    % usolutions=cell(1,length(N)); %for storing u solutions to compare
    % vsolutions=cell(1,length(N));

    pL2error = zeros(1,length(epvals));
    pLinferror = zeros(1,length(epvals));
    
    for i = 1:length(epvals)
        ep1 = epvals(i);
        disp(['epsilon=', num2str(ep1)])

        %% Discretization
        %discretization of top/bottom walls
        stb = xmin+ds_x/2:ds_x:xmax-ds_x/2; stb = stb';
        %discretization of left/right wall (inlet/outlet)
        slr = ymin+ds_y/2:ds_y:ymax-ds_y/2; slr = slr';
        % Define coordinates on each wall (x-coord,y-coord) (source points)
        y1_top = stb;   y2_top = ymax*ones(size(stb)); % top wall coordinates (y1_top,y2_top)
        %unit normals for top:
        normals_top=zeros(length(y1_top),2);
        normals_top(:,2)=1;
        y1_bot = stb;   y2_bot = ymin*ones(size(stb)); % bottom wall coordinates (y1_bot,y2_bot)
        %unit normals for bottom
        normals_bot=zeros(length(y1_bot),2);
        normals_bot(:,2)=-1;
        y1_left = xmin*ones(size(slr));   y2_left = slr; % left wall coordinates (y1_left,y2_left)
        %unit normals for left side
        normals_left=zeros(length(y1_left),2);
        normals_left(:,1)=-1;
        y1_right = xmax*ones(size(slr));   y2_right = slr; % right wall coordinates (y1_right,y2_right)
        %unit normals for right side
        normals_right=zeros(length(y1_right),2);
        normals_right(:,1)=1;
        
        %coordinates of boundary source points
        y1 = [y1_top; y1_bot; y1_left; y1_right]; %x-coordinates of all boundary points
        y2 = [y2_top; y2_bot; y2_left; y2_right]; %y-coordinates of all boundary points
        
        % Define weights cooresponding to wall coordinates
        wt = [ds_x*ones(size(y1_top)); ds_x*ones(size(y1_bot)); ds_y*ones(size(y1_left)); ds_y*ones(size(y1_right))];
        
        % Setting velocities on boundary
        % top velocity (no flow at solid walls; v = Da*p_T in permeable)
        u1_top=zeros(size(y1_top));
        u2_top=zeros(size(y1_top));
        % bottom velocity (no flow at solid walls; v = -Da*p_T in permeable)
        u1_bot=zeros(size(y1_bot));
        u2_bot=zeros(size(y1_bot));
        % Analytical velocity in permeable region
        idx_perm = find(perm_min <= y1_top & y1_top <= perm_max);
        u2_top(idx_perm) = -Da*G*sinh(eta*(y1_top(idx_perm)-xm))/(eta*cosh(eta*L/2));
        u2_bot(idx_perm) = Da*G*sinh(eta*(y1_top(idx_perm)-xm))/(eta*cosh(eta*L/2));
        % inlet: poiseuille flow
        u1_left=G*(y2_left/Ly.*(1-y2_left/Ly));
        u2_left=zeros(size(y1_left));
        % outlet: scaled poiseuille flow
        u1_right = chi*u1_left;
        u2_right = u2_left;
        % vectors containing all velocity values
        u1 = [u1_top; u1_bot; u1_left; u1_right];
        u2 = [u2_top; u2_bot; u2_left; u2_right];

        % % MRS
        % Step 1: Use boundary velocities to compute the forces on the boundary
        f = RegStokeslets2D_velocitytoforce([y1,y2],[y1,y2],[u1,u2],ep1,mu, blob,wt);
        f1 = f(:,1);
        f2 = f(:,2);

        % Step 2: Use boundary forces to pressure at target points
        % Set up grid along strip in center of channel.
        xx = (xm-0.5 : ds_x : xm+0.5)'; ny = length(xx);
        yy = (ymin : H/14 : ymax)'; nx = length(yy);
        [xg,yg]=meshgrid(xx ,yy);
        % Calculate MRS pressure along center strip away from boundary
        Pmid_MRS = RegStokeslets2D_forcetopressure([y1,y2],[f1,f2],[xg,yg],ep1,mu, blob, wt);
        
        %% Calculate Current Errors
        % Using the FD pressure solution as the true values
        % FD scheme
        %pressures at (x,y)=(xmax,ymax)
        p1L = c - xmax + G*tanh(eta*L/2)/eta; 
        p1R = c + L - xmax - G*tanh(eta*L/2)/eta;
        % Boundary pressure
        P1 = c1*sinh(eta*(xx-xm))*cos(eta*(H)).*(xx<L+c).*(xx>c) ...
            + (-G*xx + bL).*(xx<=c) + (-G*xx + bR).*(xx>=L+c);
        % Pressure on grid
        Pmid_FD=0*xg; Pmid_FD(1,:)=P1; Pmid_FD(end,:)=P1; Pmid_FD(:,1)=P1(1); Pmid_FD(:,end)=P1(end);
        Pmid_FD = ones(nx,1)*P1';
        dx = mean(diff(xx)); dy = mean(diff(yy));
        for iter=1:4001
            tmp = (Pmid_FD(1:nx-2,2:ny-1) + Pmid_FD(3:nx,2:ny-1))*dx^2  + (Pmid_FD(2:nx-1,1:ny-2) + Pmid_FD(2:nx-1,3:ny) )*dy^2;
            tmp = tmp/2/(  dx^2 + dy^2 );
            if mod(iter,600)==1
                sum(sum( abs(tmp-Pmid_FD(2:nx-1,2:ny-1) ).^2 *dx*dy ));
            end
            corr= sqrt(sum(sum( abs(tmp-Pmid_FD(2:nx-1,2:ny-1) ).^2  *dx*dy )   ) );
            Pmid_FD(2:nx-1,2:ny-1) = tmp;
        end

        diffp = Pmid_MRS(:,1) - Pmid_FD;
        
        pL2error(i) = sqrt(sum(sum( abs(diffp).^2  *dx*dy )   ) ); %sqrt(ds_y*sum(diffp.^2))/norm(u1_left,2);
        pLinferror(i) = max(max(abs(diffp)))/norm(Pmid_MRS,inf);
        
    end

    %%
    % Save Current Error results and update figure
    pErrorMatrixL2(k,:) = pL2error; % save in row k
    pErrorMatrixLinf(k,:) = pLinferror;
    
    name = ['N = ' num2str(N)];
    
    figure(fig1); hold on;
    loglog(epvals, pL2error,'o-', 'LineWidth', 2.5, 'MarkerSize', ...
       10,'DisplayName',name)
    hold off;

    figure(fig2); hold on;
    loglog(epvals,pLinferror,'x--','Linewidth',2.5, 'MarkerSize',10,'DisplayName',name)
    hold off;
    
 
end
