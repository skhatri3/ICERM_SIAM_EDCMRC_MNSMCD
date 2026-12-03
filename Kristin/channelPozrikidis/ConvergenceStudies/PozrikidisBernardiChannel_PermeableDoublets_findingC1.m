%Example 3 of Cortez, Fluids 2021
%Channel with inflow and part of membrane permeable

%Developed by Ricardo Cortez, Brittany Leathers, and Michaela Kubacki
%July 2024

%Updated September 2024 to allow for different choices of epsilon for
%Stokeslets and Source Doublets.

% Modified by Kurianski for Pozrikidis channel Nov. 2026 to use work based
% on Pozrikidis and Bernardi et al.

clear; 
close all
%currDate = datestr(datetime);

%mkdir(currDate)
%currPath = [pwd,'/',currDate];
format long

%% Parameters to set 

% Model Parameters
mu = 1; % viscosity
% Darcy number
Da = 0.3;
% Use Newton's method to compute eta eigenvalue from Bernardi solution method
eta = sqrt(2*Da);
fun = @(lam) (Da-H/2)*lam*cot(lam*H)*cos(lam*H) + cos(lam*H)/2 - H*lam*sin(lam*H)/2;
eta = fzero(fun, eta);
% constant determining inflow velocity profile
G = 4;
% Scaled velocity profile at outlet
chi = 1;

% Regularization and discretization parameters
blob = 2; % blob choice (1 is phi and 2 is psi)
ep2 = 0.0002; % Keeping ep2 constant (looking for C1 in ep1 = C1ds)
Nvals = [40 60 80 100 120 140 160];
C1vals = linspace(0.1,0.5,20);

% Setting up channel

%       top (solid with permeable region)
%         +"""""""""................"""""""""+
%         |->\                                    |->\
%         |-->|                                  |-->|
%         |-->|                                  |-->|
%         |->/                                   |->/                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                   |   
%         +"""""""""................"""""""""+
%    bottom (solid with permeable region)

% Channel Geometry same as Pozrikidis
L = 3;
c = 2;
H = 1;
xmin = 0;
xmax = xmin + L + 2*c;
ymin = 0;
ymax = ymin + 2*H;
perm_min = c;  %start of permeable part
perm_max = L + c;  %end of permeable part
xm = (xmax + xmin)/2; % midpoint in x-direction

% Set up error matrix and initialize figure
ErrorMatrix = zeros(length(Nvals),length(C1vals));

% Net Flow Error Plot
figure;
hold on;
set(gca, 'FontSize', 17);
xlabel('$C_1$', 'FontSize', 18,'Interpreter','latex')
ylabel('Error', 'FontSize', 17)
title('Net Flow Rate, $\beta = 0.00018$, using blob $\psi$',...
    'FontSize', 18,'Interpreter','latex')

% Omit if not running in parallel
if isempty(gcp('nocreate'))
    parpool; % start default parallel pool if none exists
end

for k = 1:length(Nvals)
    N = Nvals(k);
    disp(['N=', num2str(N)]);

    errorC1 = zeros(size(C1vals));

    % Discretization step size
    ds_x = (xmax - xmin)/N;
    ds_y = (ymax - ymin)/( ceil((ymax - ymin)/ds_x));

    %discretization step of top/bottom walls
    stb = xmin+ds_x/2:ds_x:xmax-ds_x/2; stb = stb';
    %discretization step of left/right wall (inlet/outlet)
    slr = ymin+ds_y/2:ds_y:ymax-ds_y/2; slr = slr';
    % Define coordinates on each wall (x-coord,y-coord) (source points)
    y1_top = stb;   y2_top = ymax*ones(size(stb)); % top wall coordinates (y1_top,y2_top)
    y1_bot = stb;   y2_bot = ymin*ones(size(stb)); % bottom wall coordinates (y1_bot,y2_bot)
    y1_left = xmin*ones(size(slr));   y2_left = slr; % left wall coordinates (y1_left,y2_left)
    y1_right = xmax*ones(size(slr));   y2_right = slr; % right wall coordinates (y1_right,y2_right)
    %coordinates of boundary points
    y1 = [y1_top; y1_bot; y1_left; y1_right]; %x-coordinates of all boundary points
    y2 = [y2_top; y2_bot; y2_left; y2_right]; %y-coordinates of all boundary points
    y = [y1, y2];

    % Define unit normals on each side
    % unit normals for top:
    normals_top=zeros(length(y1_top),2); normals_top(:,2)=1;
    % unit normals for bottom
    normals_bot=zeros(length(y1_bot),2); normals_bot(:,2)=-1;
    % unit normals for left side
    normals_left=zeros(length(y1_left),2); normals_left(:,1)=-1;
    % unit normals for right side
    normals_right=zeros(length(y1_right),2); normals_right(:,1)=-1;
    % all unit normals
    normals=[normals_top; normals_bot; normals_left; normals_right];

    % Define weights cooresponding to wall coordinates using midpoint rule
    wt = [ds_x*ones(size(y1_top)); ds_x*ones(size(y1_bot)); ds_y*ones(size(y1_left)); ds_y*ones(size(y1_right))];

    %indices of permeable region
    perm_idx = find(y1_top < perm_min & y1_top > perm_max);
    
    %velocity on boundary
    %top
    u1_top=zeros(size(y1_top)); u2_top=zeros(size(y1_top));
    %bottom
    u1_bot=zeros(size(y1_bot)); u2_bot=zeros(size(y1_bot));
    % Analytical velocity in permeable region on top and bottom
    u2_top(perm_idx) = -Da*G*sinh(eta*(y1_top(perm_idx) - xm))/(eta*cosh(eta*L/2));
    u2_bot(perm_idx) = Da*G*sinh(eta*(y1_top(perm_idx) - xm))/(eta*cosh(eta*L/2));
    %inlet : poiseulle flow
    u1_left=G*(y2_left/(ymax-ymin).*(1-y2_left/(ymax-ymin))); u2_left = zeros(size(y1_left));
    u1_right = chi*u1_left; u2_right = zeros(size(y1_right));
    
    parfor i = 1:length(C1vals)
        C1=C1vals(i);
        
        %regularization parameter
        ep1 = C1*(ds_x)^(1/2); % should I use ds_x or ds_y??

        % Where did th evalues below come from?
        %permeability coefficient (assuming constant for the permeable region) 
        % for blob 1
        %b = 0.011843080738230*ep2; % for b = 0.0001 (beta 1)
        %b = 0.004247164369662*ep2; % for b = 0.00018
        %b = 0.0282306994128518*ep2; % for b = 0.00024 flow
    
        %permeability coefficient (assuming constant for the permeable region) 
        % for blob 2
        % b=0.010733*ep2; % for b = 0.00024 (beta 3)
        % b = 2.028e-07 - 0.0001483*ep1 + 0.008181*ep2
        b = 0.00805*ep2; % for b = 0.00018 (beta 2)
        % b = 0.004472*ep2; % for b = 0.0001 (beta 1)
        
        %beta vector for function;
        beta= zeros(length(y1),1); 
        beta(perm_idx) = b;

        %Step 1: compute g using known boundary velocities
        u1 = [u1_top; u1_bot; u1_left; u1_right];
        u2 = [u2_top; u2_bot; u2_left; u2_right];
        g = RegStokeslets2D_velocityto_gforce_permeable_diff_ep([y1,y2],[y1,y2],...
        [u1,u2],ep1,ep2,mu,blob, perm_idx, beta, normals,wt);

        %Step 2: Find velocity in permeable region:
        y1b=y1(perm_idx);
        y2b=y2(perm_idx);

        [u_beta] = RegStokeslets2D_gtovelocity([y1,y2],g, [y1b,y2b],ep2,mu,blob, beta, normals, wt);

        %Put in the new velocities for the permeable part
        %permeable part : temporary velocity for finding g
        u1(perm_idx)=u_beta(:,1);
        u2(perm_idx)=u_beta(:,2);

        %Step 3: computing the force on boundary
        f = RegStokeslets2D_velocitytoforce([y1,y2],[y1,y2],[u1,u2],ep1,mu, blob,wt);
        f1 = f(:,1);
        f2 = f(:,2);  

        % Step 4: Calculate velocities on right hand side too
        Ufull=RegStokeslets2D_forcetovelocity([y1,y2],[f1,f2],[y1f,y2f],ep1,mu, blob, wt);
        ufull=Ufull(:,1); vfull=Ufull(:,2);

        %calculate on grid
        % [xgg,ygg] = meshgrid(ds:4*ds:Lx-ds, ds:4*ds:Ly-ds); xg=xgg(:); yg=ygg(:);
        % Ugrid=RegStokeslets2D_forcetovelocity([y1,y2],[f1,f2],[xg,yg],ep1,mu, blob, ds);
        % ug=reshape(Ugrid(:,1), length(ds:4*ds:Ly-ds), length(ds:4*ds:Lx-ds)); 
        % vg=reshape(Ugrid(:,2), length(ds:4*ds:Ly-ds), length(ds:4*ds:Lx-ds)); 
        % speed=sqrt(ug.^2+vg.^2);

        % dx=1/160;
        % dx_s(i)=dx;
        % Nx=round(xmax/dx);
        % Ny=round(ymax/dx);
        % xg=dx*(0:Nx-1)+xmin;
        % yg=dx*(0:Ny-1)+ymin;
        % [xg,yg]=ndgrid(xg,yg);
        % xgv=reshape(xg, Nx*Ny,1);
        % ygv=reshape(yg, Nx*Ny,1);

        % Ugrid=RegStokeslets2D_forcetovelocity([y1,y2],[f1,f2],[xgv,ygv],ep1,mu, blob, ds);
        % ug=reshape(Ugrid(:,1), Nx, Ny); 
        % vg=reshape(Ugrid(:,2), Nx, Ny); 
        % speed=sqrt(ug.^2+vg.^2);

        % usolutions{i}=ug;
        % vsolutions{i}=vg;
        % 
        % xgo=xg';
        % ygo=yg';

        % Check flow rates 

        % inlet
        Rin=ds*sum(dot(normals_side, [u1_left u2_left]));

        %top
        normals_top=zeros(length( y1_top),2);
        normals_top(:,2)=1;
        Rtop=ds*sum(dot(normals_top, [ufull(1:length(y1_top)), vfull(1:length(y1_top))]));

        %outlet
        x2_out= (ymin+ds/2:ds:ymax-ds/2)';
        x1_out= xmax*ones(size(x2_out));
        uu = RegStokeslets2D_forcetovelocity([y1,y2],[f1,f2],...
            [x1_out,x2_out],ep1,mu, blob,wt);
        Rout=-ds*sum(dot(normals_side, uu));

        errorC1(i)=abs(Rin+Rtop+Rout);

    end

    % Save Current Error results and update figure
    ErrorMatrix(k,:) = abs(errorC1);   
    name = ['N = ' num2str(N)];
    loglog(C1vals, ErrorMatrix(k,:),'o-', 'LineWidth', 2.5, 'MarkerSize', ...
       10,'DisplayName',name)
 
end

hold off
%%
set(gca,'YScale','log');
legend


fig_title = ['Finding C1','.fig'];

%%
%% Best fit lines

% u-Error
[minVal,indexVal] = min(ErrorMatrix,[],2); % minimize along rows, since rows correspond to fixed ds
figure
hold on
ds = 1./Nvals;
plot(ds,C1vals(indexVal),'ro','linewidth',2,'markersize',10)
p2 = polyfit(ds,C1vals(indexVal),1);
l2 = polyval(p2,ds);
plot(ds,l2,'--r','linewidth',2)



xlabel('ds=1/N'), ylabel('Epsilon')
title('Best fit line for C-values w/minimal Error, Blob \psi')
