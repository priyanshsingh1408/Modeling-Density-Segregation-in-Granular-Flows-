function [c, f, s] = pdex1pde(y, t, u, DuDy)
    global Pe A del L D Sd q Rd k bin_h bin_t h f_initial rho d g theta c_i rho_p i mu1 mu2 I0 P_array

  
    ux = (k/2)*(1/(1-exp(-k)))*(1-t)*exp(k*y);
    w = 0.5*(1/(1-exp(-k)))*(exp(k*y)-1);
   
    % Calculate shear rate
    dot_gamma = ux*k;

    a = @(u) (u + rho*(1 - u));
    b = integral( a,  y(end),0);
    c_q=(u + rho*(1 - u));
    disp(b);

    % Inertial number (I_mix)
    I_mix = (2*q*d/(L^2*sqrt(g*cos(theta)))).*dot_gamma./sqrt(b./c_q);

    % Segregation velocity (w_seg)
    mu = mu1 + (mu2 - mu1) / (1 + I0 / I_mix);
    
    % Non-dimensional form of the convection-diffusion segregation equation (Eq. 48)
    c = ux;
    f = (1/Pe)*DuDy - A*(1 - u)*u*dot_gamma./(mu*b);
    s = -w*DuDy;
end