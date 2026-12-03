%% Domain [-L-c, L+c] x [-H, H]

clear
close all

% Model Parameters
Da = 0.3; % Darcy Number
mu = 1; % Viscosity
% Channel Geometry -(Lx+c0) < x < Lx+c0, -H < h < H
H=1; Ly = H;
Lx = 1.5;  c0 = 2;
% The inlet flow is parabolic based on a constant pressure gradient -G
G=4;   ep = H/14/2;
% % Find lambda by Newton's method
% F=@(z) z*(Da/H-1)+Da/H*z.*cos(z)+sin(z);
% Fp=@(z) (Da/H-1)+Da/H*cos(z)-Da/H*z*sin(z)+cos(z);
% z=1; for iter=1:16
% z=z-F(z)/Fp(z); end 
% lam = z/2/Ly;
% Use Newton's method to compute eta eigenvalue
fun = @(lam) (Da-H/2)*lam*cot(lam*H)*cos(lam*H) + cos(lam*H)/2 - H*lam*sin(lam*H)/2;
eta0 = sqrt(2*Da);
eta = fzero(fun, eta0);
% define the functions g(y) and g'(y) from the notes
g=@(y) (Da - H/2)*cot(eta*H)*sin(eta*y) + y/2.*cos(eta*y);
gp=@(y) (Da - H/2)*eta*cot(eta*H)*cos(eta*y) + 1/2.*cos(eta*y) - eta*y/2.*sin(eta*y);
% compute the coeficients/parameters
bR = Lx*(-G) *(tanh(eta*Lx)/eta/Lx -1 );
c1=(-G)/eta/cosh(eta*Lx)/cos(eta*H) ; 
bL = - bR;

xx = (-Lx-c0 : 2*(Lx+c0)/100 : Lx+c0)';
yy = (-H : H/14 : H)';
%pressures at (x,y)=(Lx,H)
p1L = c1 * sinh(eta*Lx) *cos(eta*H); %Francesca
vtop = c1 * sinh(eta*xx) *g(H); %Francesca

[xg,yg]=meshgrid( xx , (-H : H/14 : H)); nx = length( (-H : H/14 : H) ); ny = length(xx);
P1 = (c1 * sinh(eta*xx) *cos(eta*H)) .*(xx<Lx).*(xx>-Lx) ...
    +(-G*(xx-Lx)+p1L).*(xx>=Lx)  +(-G*(xx+Lx)-p1L).*(xx<=-Lx);


pg=0*xg; pg(1,:)=P1; pg(end,:)=P1; pg(:,1)=P1(1); pg(:,end)=P1(end);
pg = ones(nx,1)*P1';
levls = [(12:-1:0) ]; levls=[levls -levls];
dx = mean(diff(xx)); dy = mean(diff(yy));
for iter=1:4001
    tmp = (pg(1:nx-2,2:ny-1) + pg(3:nx,2:ny-1))*dx^2  + (pg(2:nx-1,1:ny-2) + pg(2:nx-1,3:ny) )*dy^2;
    tmp = tmp/2/(  dx^2 + dy^2 );
    if mod(iter,600)==1,
            sum(sum( abs(tmp-pg(2:nx-1,2:ny-1) ).^2  *dx*dy )    );
    end
       corr= sqrt(sum(sum( abs(tmp-pg(2:nx-1,2:ny-1) ).^2  *dx*dy )   ) );
        pg(2:nx-1,2:ny-1) = tmp;
end
disp(['the L2 norm of the last correction was ',num2str(corr)])
[C,h] =contourf(xg,yg,pg, levls);axis equal
clabel(C,h)
title('Contours of Francesca''s pressure')
xlabel(['Da = ', num2str(Da),  ', ', ...
    'G = ', num2str(G),  ', ', ...
    '(L,H) = (', num2str(Lx),',',num2str(H),')',  ', ', ...
    'c = ', num2str(c0),   ...
    ''])
set(gca,'FontSize',16)

%% Shift domain to [0, L+2*c] x [0, 2*H]
clear
close all

% setting the viscosity
mu = 1; 
% Darcy number
Da = 0.3;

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

% epsilon
ep = H/14/2;

% Use Newton's method to compute eta eigenvalue
fun = @(lam) (Da-H/2)*lam*cot(lam*H)*cos(lam*H) + cos(lam*H)/2 - H*lam*sin(lam*H)/2;
eta0 = sqrt(2*Da);
eta = fzero(fun, eta0);

% Set up grid and pressure at the boundaries
xx = (xmin : 2*xmax/100 : xmax)'; 
yy = (ymin : H/14 : ymax)';
nx = length(yy);
ny = length(xx);
%pressures at (x,y)=(xmax,ymax)
p1L = c - xmax + G*tanh(eta*L/2)/eta;  %c1 * sinh(eta*Lx) *cos(eta*H); %Francesca
p1R = c + L - xmax - G*tanh(eta*L/2)/eta;
% define the function g(y) from the notes
g=@(y) (Da - H/2)*cot(eta*H)*sin(eta*(y-H)) + (y-H)/2.*cos(eta*(y-H));
% define coefficients found when deriving pressure and imposing continuity
c1 = -G/(eta*cosh(eta*L/2)*cos(eta*H));
bL = G*(c + tanh(eta*L/2)/eta);
bR = G*xmax - bL;
vtop = c1 * sinh(eta*(xx-xm)) *g(2*H); %Francesca

[xg,yg]=meshgrid(xx ,yy);
P1 = c1*sinh(eta*(xx-xm))*cos(eta*(H)).*(xx<L+c).*(xx>c) ...
    + (-G*xx + bL).*(xx<=c) + (-G*xx + bR).*(xx>=L+c);

pg=0*xg; pg(1,:)=P1; pg(end,:)=P1; pg(:,1)=P1(1); pg(:,end)=P1(end);
pg = ones(nx,1)*P1';
levls = [(12:-1:0) ]; levls=[levls -levls];
dx = mean(diff(xx)); dy = mean(diff(yy));
for iter=1:4001
    tmp = (pg(1:nx-2,2:ny-1) + pg(3:nx,2:ny-1))*dx^2  + (pg(2:nx-1,1:ny-2) + pg(2:nx-1,3:ny) )*dy^2;
    tmp = tmp/2/(  dx^2 + dy^2 );
    if mod(iter,600)==1
            sum(sum( abs(tmp-pg(2:nx-1,2:ny-1) ).^2 *dx*dy ));
    end
       corr= sqrt(sum(sum( abs(tmp-pg(2:nx-1,2:ny-1) ).^2  *dx*dy )   ) );
       pg(2:nx-1,2:ny-1) = tmp;
end
disp(['the L2 norm of the last correction was ',num2str(corr)])
[C,h] =contourf(xg,yg,pg, levls);axis equal
hold on
plot([L+c, L+c], [ymin, ymax], '--k', [c, c], [ymin, ymax], '--k', 'LineWidth', 2)
clabel(C,h)
title('Contours of Francesca''s pressure using FD')
xlabel(['Da = ', num2str(Da),  ', ', ...
    'G = ', num2str(G),  ', ', ...
    '(L,H) = (', num2str(L),',',num2str(H),')',  ', ', ...
    'c = ', num2str(c),   ...
    ''])
set(gca,'FontSize',16)