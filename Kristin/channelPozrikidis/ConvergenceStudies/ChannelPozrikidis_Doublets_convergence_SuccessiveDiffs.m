%Example 3 of Cortez, Fluids 2021
%Channel with inflow/outflow and part of membrane permeable
%Using St+SD

%Developed by Ricardo Cortez, Brittany Leathers, and Michaela Kubacki
%July 2024

%Modified by Kristin Kurianski
%Dec 2026

clear all
close all

addpath('../stokeslets_codes');

format long

% Choose where to compute error
error_type = 'grid'; % on grid inside channel
%error_type = 'outlet'; % at the outlet-3*ep (with outlet not set)

% Create directory for saving figures
dformat = datetime; % Put date and time in directory name
dformat.Format = "ddMMMyyyy_'time_h'HH'm'mm's'ss";
directoryName = [error_type,'Error_StSD_SuccessiveDiffs', char(dformat)];
mkdir(directoryName)
currPath = [pwd,'/',directoryName];
format long

%% Parameters
%set Darcy number
Da = 0.3;
%viscosity
mu = 1;

%number of points on boundary where velocity is set and force is computed
%Nvals = [15, 30, 60, 120, 240, 480];
Nvals = [20,40,80,160,320,640];

%blob choice: 1 is phi, 2 is psi
blob=2;

% Poiseuille flow strength
G = 4;
% chi in PC paper: "dimensionless coeff. determining exit flow rate"
chi = 1;


% Channel geometry
L = 3; % length of permeable portion of the channel
H = 1; % radius of the channel
c = 4*H; % extension length of the channel
xmin = 0;
xmax = L + 2*c;
xmid = (L+2*c)/2;
ymin = 0;
ymax = 2*H;
xm = (xmax + xmin)/2;
perm_min = c;  %start of permeable part
perm_max = L + c;  %end of permeable part
% Poiseuille flow function for inlet and outlet
pois_fun = @(y) -G*(y - ymin).*(y - ymax)/2;

% Necessary for FB solution
% Use Newton's method to compute eta
eta0 = sqrt(2*Da);
fun = @(n) (Da-H/2)*n*cot(n*H)*cos(n*H) + cos(n*H)/2 - H*n*sin(n*H)/2;
eta = fzero(fun, eta0);

usolutions=cell(1,length(Nvals)); %for storing u solutions to compare
vsolutions=cell(1,length(Nvals));
error = zeros(1,length(Nvals));
errorOut = zeros(1,length(Nvals));
errorTop = zeros(1,length(Nvals));

%%
for k=1:length(Nvals)
    N = Nvals(k);
    disp(['N=', num2str(N)]);

    %discretization of channel
    ds = (ymax-ymin)/N; % Adjust later to have different dx dy
    %ds_x = (xmax - xmin)/N;
    %ds_y = (ymax - ymin)/( ceil((ymax - ymin)/ds_x));

    %%
    %regularization parameters (Correct coefficient TBD numerically)
    ep = 0.05/sqrt(5)*160^(1/4)*ds^(1/4);
    
    %discretization of top and bottom (using midpoints):
    s = ds/2:ds:xmax-ds/2;
    s = s';
    %top wall coordinates (x,y) = (y1_top,y2_top)
    y1_top=s;
    y2_top = ymax*ones(size(y1_top));
    %bottom wall coordinates (x,y) = (y1_bot,y2_bot)
    y1_bot = s;
    y2_bot = ymin*ones(size(y1_bot));
    %left-hand wall coordinates (x,y) = (y1_side,y2_side)
    y2_left = (ymin+ds/2:ds:ymax-ds/2)';
    y1_left = xmin*ones(size(y2_left));
    %right-hand wall coordinates (x,y) = (y1_side,y2_side)
    y2_right = (ymin+ds/2:ds:ymax-ds/2)';
    y1_right = xmax*ones(size(y2_right));
    
    %unit normals for top:
    normals_top=zeros(length(y1_top),2);
    normals_top(:,2)=1;
    %unit normals for bottom
    normals_bot=zeros(length(y1_bot),2);
    normals_bot(:,2)=-1;
    %unit normals for left side
    normals_left = zeros(length(y1_left),2);
    normals_left(:,1) = -1;
    %unit normals for right side
    normals_right = zeros(length(y1_left),2);
    normals_right(:,1) = 1;
    
    % Define weights cooresponding to wall coordinates
    wt = ds*ones(size(y1)); % Need to change if changing dx dy

    %velocity on boundary (contribution from St)
    %top
    u1_top = zeros(size(y1_top));
    u2_top = zeros(size(y1_top));
    %bottom
    u1_bot = zeros(size(y1_bot));
    u2_bot = zeros(size(y1_bot));
    %left side: poiseulle flow
    u1_left = pois_fun(y2_left);
    u2_left = zeros(size(y1_left));
    %right side: scaled poiseulle flow
    u1_right = chi*u1_left;
    u2_right = zeros(size(y1_right));

    if strcmp(error_type, 'grid')
        %all coordinates of boundary points
        y1 = [y1_top; y1_bot; y1_left; y1_right];
        y2 = [y2_top; y2_bot; y2_left; y2_right];
        %all unit normals
        normals = [normals_top; normals_bot; normals_left; normals_right];
        % all velocities where stokeslets set
        u1 = [u1_top; u1_bot; u1_left; u1_right];
        u2 = [u2_top; u2_bot; u2_left; u2_right];
    elseif strcmp(error_type, 'outlet')
        y1 = [y1_top; y1_bot; y1_left];
        y2 = [y2_top; y2_bot; y2_left];
        %all unit normals
        normals = [normals_top; normals_bot; normals_left];
        % all velocities
        u1 = [u1_top; u1_bot; u1_left];
        u2 = [u2_top; u2_bot; u2_left];
    end
    

    % Step 1: Compute forces on boundary
    % permeability
    beta = zeros(length(y1),1);
    idx_perm = find(c < y1 & y1 < L+c);
    b = 0.008136682703766*ep - 0.000001993238909;
    beta(idx_perm) = b;
    % compute g forces
    g = RegStokeslets2D_velocityto_gforce_permeable([y1,y2],[y1,y2],...
        [u1,u2], ep, mu, blob, idx_perm, beta, normals, wt);
    g1 = g(:,1);
    g2 = g(:,2);

    % Step 2: Find velocity in permeable region
    % Boundary points for permeable section
    y1b=y1(idx_perm);
    y2b=y2(idx_perm);
    [u_perm] = RegStokeslets2D_gtovelocity([y1,y2], g, [y1b,y2b], ep, mu, blob, beta, normals, wt);
    u1_perm = u_perm(:,1);
    u2_perm = u_perm(:,2);
    u2_top(idx_perm) = u1_perm;
    u2_bot(idx_perm) = u2_perm;
    

    % Step 3: Use velocity from St+SD to find forces on boundary
    f = RegStokeslets2D_velocitytoforce_KK([y1,y2], [y1,y2], [u1,u2], ep, mu, blob, wt);
    f1 = f(:,1);
    f2 = f(:,2);

    % Step 4: Compute flow in the channel (St)
    % Calculate velocity on Grid
    % Need a buffer from the boundary for optimal convergence. Using 3ep.
    dist = 0.1;
    dxg = 1/200;
    Nx = round((xmax-2*dist)/dxg);
    Ny = round((ymax - 2*dist)/dxg);
    xg = linspace(dist,xmax-dist,Nx);
    yg = linspace(dist,ymax-dist,Ny);
    [xgg,ygg] = meshgrid(xg,yg);
    xg = xgg(:);
    yg = ygg(:);
    Ugrid=RegStokeslets2D_forcetovelocity([y1,y2],[f1,f2],[xg,yg],ep,mu,blob, wt);
    ug=reshape(Ugrid(:,1), Nx, Ny);
    vg=reshape(Ugrid(:,2), Nx, Ny);
    speed=sqrt(ug.^2+vg.^2);
    usolutions{k} = ug;
    vsolutions{k} = vg;
    xgo = xg';
    ygo = yg';

    % Check flow rates
    % All velocities on boundaries are set so these should be fine
    % inlet
    Rin=ds*sum(dot(normals_left, [u1_left u2_left]));
    %top
    idx_perm_topbot = find(y1_top > c & y1_top < L+c);
    Rtop=ds*sum(dot([normals_top(idx_perm_topbot,1), normals_top(idx_perm_topbot,2)], [u1_top(idx_perm_topbot), u2_top(idx_perm_topbot)]));
    %bottom
    Rbot=ds*sum(dot([normals_bot(idx_perm_topbot,1), normals_bot(idx_perm_topbot,2)], [u1_bot(idx_perm_topbot), u2_bot(idx_perm_topbot)]));
    %outlet
    Rout=-ds*sum(dot(normals_right,  [u1_right u2_right]));

    error(k)=Rin+Rtop+Rbot+Rout;
    errorOut(k)=Rout;
    errorTop(k) = Rtop;

end
%% Net Flow Plot

colorp=[0.4940, 0.1840, 0.5560];
colorlb=[0.3010, 0.6450, 0.9930];
colorg=[0.4660, 0.6740, 0.1880];
colordb=	[0, 0.4470, 0.7410];

% for plotting 1/N and 1/N^2 in error plots
forploty0=0.1;
forplotdx0=20;
dxforplot=1./Nvals;
yforplot=forploty0/forplotdx0^1*dxforplot.^1;
forploty02=20;
forplotdx02=10;
dxforplot2=1./Nvals;
yforplot2=forploty02/forplotdx02^2*dxforplot2.^2;

% Net Flow Error Plot
figure;
loglog(Nvals, abs(error),'o-', 'LineWidth', 2.5, 'MarkerSize', ...
    10, 'Color', colorlb)
hold on
loglog(Nvals, yforplot2, 'LineWidth', 2,'Color', colorg)
text(200,1.6/1000000,'$1/N^2$', 'Color', colorg, 'FontSize', 14, ...
    'Interpreter', 'latex');
hold off
axis([min(Nvals) max(Nvals) 1e-10 1]);
set(gca, 'FontSize', 17);
xlabel('$N$', 'FontSize', 18,'Interpreter','latex')
ylabel('Error', 'FontSize', 17)
title('Net Flow Rate, $\beta = 0.00018$, $\epsilon_1 = Cds^{1/2}$, $\epsilon_2 = C(ds)^{2/5}$, blob $\psi$',...
    'FontSize', 18,'Interpreter','latex')
pError = [0 abs(error(1:end-1))./abs(error(2:end))];

table(Nvals',abs(error)',pError','VariableNames',{'N','Net Flow Error','Order-Est'})

% Rout Error Plot
% figure;
% %loglog(Nvals, abs(errorOut),'o-', 'LineWidth', 2.5, 'MarkerSize', ...
% %       10, 'Color', colorlb)
% hold on
% loglog(Nvals, yforplot2, 'LineWidth', 2,'Color', colorg)
% text(200,1.6/1000000,'$1/N^2$', 'Color', colorg, 'FontSize', 14, ...
%     'Interpreter', 'latex');
% hold off
% axis([min(Nvals) max(Nvals) 1e-10 1]);
% set(gca, 'FontSize', 17);
% xlabel('$N$', 'FontSize', 18,'Interpreter','latex')
% ylabel('Error', 'FontSize', 17)
% title('Outflow Error, $\beta = 0.00018$, $\epsilon_1 = C ds^{1/2}$, $\epsilon_2 = C(ds)^{2/5}$, blob $\psi$',...
%     'FontSize', 18,'Interpreter','latex')
% pOutError = [0 abs(errorOut(1:end-1))./abs(errorOut(2:end))];

%table(Nvals',abs(errorOut)',pOutError','VariableNames',{'N','Out Flow Error','Order-Est'})

% Rtop Error Plot
% figure;
% %loglog(Nvals, abs(errorTop),'o-', 'LineWidth', 2.5, 'MarkerSize', ...
% %       10, 'Color', colorlb)
% hold on
% %loglog(Nvals, yforplot2, 'LineWidth', 2,'Color', colorg)
% text(200,1.6/1000000,'$1/N^2$', 'Color', colorg, 'FontSize', 14, ...
%     'Interpreter', 'latex');
% hold off
% axis([min(Nvals) max(Nvals) 1e-10 1]);
% set(gca, 'FontSize', 17);
% xlabel('$N$', 'FontSize', 18,'Interpreter','latex')
% ylabel('Error', 'FontSize', 17)
% title('Topflow Error, $\beta = 0.00018$, $\epsilon_1 = C ds^{1/2}$, $\epsilon_2 = C(ds)^{2/5}$, blob $\psi$',...
%     'FontSize', 18,'Interpreter','latex')
% pTopError = [0 abs(errorTop(1:end-1))./abs(errorTop(2:end))];

%table(Nvals',abs(errorTop)',pOutError','VariableNames',{'N','Top Flow Error','Order-Est'})




%% Calculate successive difference errors
d1u=zeros(1, length(Nvals));
d2u=zeros(1, length(Nvals));
dmaxu=zeros(1, length(Nvals));

d1v=zeros(1, length(Nvals));
d2v=zeros(1, length(Nvals));
dmaxv=zeros(1, length(Nvals));

for k=1:length(Nvals)-1
    % calculate differences from fine to coarse
    ufine=usolutions{k+1};
    ucoarse=usolutions{k};
    diffu=(ucoarse-ufine);
    vfine=vsolutions{k+1};
    vcoarse=vsolutions{k};
    diffv=(vcoarse-vfine);
    % compute difference norms L1, L2, Linf
    dx=dxg;
    d1u(1, k)= dx^2*sum(sum(abs(diffu)));
    d2u(1, k)= sqrt(dx^2*sum(sum(diffu(:,:).^2)));
    dmaxu(1, k)= max(max(abs(diffu)));
    d1v(1, k)= dx^2*sum(sum(abs(diffv)));
    d2v(1, k)= sqrt(dx^2*sum(sum(diffv(:,:).^2)));
    dmaxv(1, k)= max(max(abs(diffv)));

end
%% Tables of errors with order estimates
p1u = [0 d1u(1,1:end-2)./d1u(1,2:end-1)];
p1v = [0 d1v(1,1:end-2)./d1v(1,2:end-1)];
p2u = [0 d2u(1,1:end-2)./d2u(1,2:end-1)];
p2v = [0 d2v(1,1:end-2)./d2v(1,2:end-1)];
pmaxu = [0 dmaxu(1,1:end-2)./dmaxu(1,2:end-1)];
pmaxv = [0 dmaxv(1,1:end-2)./dmaxv(1,2:end-1)];
table(Nvals(2:end)',d1u(1,1:end-1)',p1u',d1v(1,1:end-1)',p1v','VariableNames',{'N','L1-u','u_orderEst','L1-v','v_orderEst'})
table(Nvals(2:end)',d2u(1,1:end-1)',p2u',d2v(1,1:end-1)',p2v','VariableNames',{'N','L2-u','u_orderEst','L2-v','v_orderEst'})
table(Nvals(2:end)',dmaxu(1,1:end-1)',pmaxu',dmaxv(1,1:end-1)',pmaxv','VariableNames',{'N','Linf-u','u_orderEst','Linf-v','v-orderEst'})

%% Allnorms refinement plots

colorp=[0.4940, 0.1840, 0.5560];
colorlb=[0.3010, 0.6450, 0.9930];
colorg=[0.4660, 0.6740, 0.1880];
colordb=	[0, 0.4470, 0.7410];

forploty0=100;
forplotdx0=10;
dxforplot=1./Nvals;
yforplot=forploty0/forplotdx0^1*dxforplot.^1;
forploty02=100;
forplotdx02=10;
dxforplot2=1./Nvals;
yforplot2=forploty02/forplotdx02^2*dxforplot2.^2;

% Horizontal Velocity

fig1 = figure;
% Inf-Norm
loglog(Nvals, dmaxu,'o-', 'LineWidth', 3, 'MarkerSize', ...
    10, 'Color', colorlb)
hold on
% 2-Norm
loglog(Nvals, d2u, 's-', 'LineWidth', 3,'MarkerSize', 10, 'Color', colordb);
% 1-Norm
loglog(Nvals, d1u, 'd-', 'LineWidth', 3,'MarkerSize', 10,'Color', colorp);
% Compare to 1/N^2
loglog(Nvals, yforplot2, 'LineWidth', 2,'Color', colorg)
text(100,1/10000,'1/N^2', 'Color', colorg, 'FontSize', 16);
% Compare to 1/N
loglog(Nvals, yforplot,'--','LineWidth', 2,'Color', colorg)
text(100,1/10000,'1/N', 'Color', colorg, 'FontSize', 16);
hold off
legend('L^{\infty}', 'L^2', 'L^1');
axis([min(Nvals) Nvals(end-1) 10^(-6) 10]);
set(gca, 'FontSize', 12);
xlabel('N', 'FontSize', 18)
ylabel('Error', 'FontSize', 18)
title(['u-Error,  $\epsilon = $', num2str(ep), ' using blob $\psi$'],...
    'FontSize', 18,'Interpreter','latex')
figsave_title = ['ugrid_error_StokesletsOnly','.fig'];
pngsave_title = ['ugrid_error_StokesletsOnly','.png'];
savefig([currPath,'/',figsave_title])
saveas(gcf, fullfile(currPath, pngsave_title))
hold off

% Vertical Velocity
fig2 = figure;
% Inf-Norm
loglog(Nvals, dmaxv,'o-', 'LineWidth', 3, 'MarkerSize', ...
    10, 'Color', colorlb)
hold on
% 2-Norm
loglog(Nvals, d2v, 's-', 'LineWidth', 3,'MarkerSize', 10, 'Color', colordb);
% 1-Norm
loglog(Nvals, d1v, 'd-', 'LineWidth', 3,'MarkerSize', 10,'Color', colorp);
loglog(Nvals, yforplot2, 'LineWidth', 2,'Color', colorg)
text(100,1/10000,'1/N^2', 'Color', colorg, 'FontSize', 16);
hold off
legend('L^{\infty}', 'L^2', 'L^1');
axis([min(Nvals) Nvals(end-1) 10^(-6) 10]);
set(gca, 'FontSize', 12);
xlabel('N', 'FontSize', 18)
ylabel('Error', 'FontSize', 18)
title(['v-Error,  $\epsilon = $', num2str(ep), ' using blob $\psi$'],...
    'FontSize', 18,'Interpreter','latex')
figsave_title = ['vgrid_error_StokesletsOnly','.fig'];
pngsave_title = ['vgrid_error_StokesletsOnly','.png'];
savefig([currPath,'/',figsave_title])
saveas(gcf, fullfile(currPath, pngsave_title))
hold off

% Save data for current run
clear fig1 fig2 % don't save figure handles
save(fullfile(currPath, 'RunData.mat'))