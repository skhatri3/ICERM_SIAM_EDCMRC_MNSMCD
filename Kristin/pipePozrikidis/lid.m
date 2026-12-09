function [xl,yl] = lid(R,h0)
%
% place points in a disk of radius R
% so that each point covers the same
% amount of area
%

%RADIUS AND COORDINATES OF CENTER OF THE DISK
xc = 0; yc = 0;

%Draw it
% s=(0:pi/100:2*pi)’;
% plot(R*cos(s),R*sin(s),‘r’),axis equal,hold on

%Choose h0 = target separation between points
%along a diameter (the area covered by each
%point is about (pi/3)*h0^2)

%Compute the point positions
Nloop = ceil(R/h0); %Number of loops
h = R/Nloop;  %Point separation (close but no larger than h0)
Nlid = 3*Nloop^2; %Total number of points
xl = zeros(1,Nlid); yl = xl;

ncnt = 0;
for k=0:Nloop-1
    NThisLoop = 3*(2*k+1);
    RThisLoop = (k+1/2)*h;
    dtheta = 2*pi/NThisLoop;
    for j=0:(NThisLoop-1)
        ncnt=ncnt+1;
        xl(ncnt)=RThisLoop*cos(j*dtheta) + xc;
        yl(ncnt)=RThisLoop*sin(j*dtheta) + yc;
    end
end
xl = xl(:); yl = yl(:);
% plot(xl,yl,‘.’),axis equal,hold off

% disp(['      h = ’,num2str(h)])
% disp([‘No. of points = ’,num2str(Nlid)])
% set(gca,‘fontsize’,18);

end