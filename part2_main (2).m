clear all; close all;clc;
global Pe A del L D Sd q Rd k bin_h bin_t h f_initial rho d g theta c_i rho_p mu1 mu2 I0 

%% Simulation Parameters
ts = 1;
fvollarge = 0.5;
bin_h = 1000;
bin_t = 500;
h = 1;

%% Rheological model Parameters
Pe = 189;
phi=0.58;
del = 0.024;

D = 2.24*10^(-6);
Sd = 0.29*10^(-3);
q = 0.0035;
Rd = 3.04;
k = 2.3;
I0=0.434;
mu1=tand(20.16);
mu2=tand(37.65);
c_s=2.56;
g = 9.81; theta = 16*pi/180; L = 0.4;
rho = 2.0; d = 0.003; rho_p = 2500;
c_i = 0.5; k = 2.3; q = 0.0035;
%% Initial value of concentration of large particles
f_initial = zeros(bin_h,1) + 0.5;
A= (rho-1)*(d^2)*L./(6*c_s*(del^3)*phi);
%% Initialization

y = linspace(-1,0, bin_h);
t = linspace(0, ts, bin_t);

m = 0;


%% Solve the PDE

sol1 = pdepe(m, @pdex1pde2, @pdex1ic2, @pdex1bc2, y, t);
f = sol1(:,:,1);
    




figure;
    % Take the real part of f for visualization, in case of negligible imaginary values
    f_transposed = f'; 

figure;
% Plot the transposed matrix
imagesc(t,y, real(f_transposed));

    colormap hot;
    colorbar;
    clim([0, 1]);

    
    set(gca, 'YDir', 'normal');
    xlabel('X');
    ylabel('Z');
    title('Heatmap of LP Concentration vs. Z and X');

