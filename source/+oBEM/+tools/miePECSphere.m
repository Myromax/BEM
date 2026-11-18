function [S1, S2] = miePECSphere(ka, theta, nmax)
%MIEPECSPHERE Mie scattering amplitudes of a perfectly conducting sphere
%   [S1,S2] = miePECSphere(ka, theta) for the size parameter ka and the
%   scattering angles theta (vector), following Bohren & Huffman,
%   Absorption and Scattering of Light by Small Particles (exp(-i*w*t)).
%   For the incident plane wave E_inc = x_hat*exp(1i*k*z) the far field is
%       E_s = exp(1i*k*r)/r * F,
%       F_theta =  1i/k * cos(phi) * S2(theta),
%       F_phi   = -1i/k * sin(phi) * S1(theta),
%   and the bistatic radar cross section 4*pi/k^2*(cos(phi)^2*|S2|^2 +
%   sin(phi)^2*|S1|^2). PEC limit of the Mie coefficients:
%   a_n = psi_n'(ka)/xi_n'(ka), b_n = psi_n(ka)/xi_n(ka) with the
%   Riccati-Bessel functions psi_n(x) = x j_n(x), xi_n(x) = x h_n(x).
%   nmax: number of terms (default ka + 4*ka^(1/3) + 10).

    if nargin < 3
        nmax = ceil(ka + 4*ka^(1/3) + 10);
    end
    n = (1:nmax)';
    x = ka;

    jn  = @(m) sqrt(pi/(2*x))*besselj(m+0.5,x);
    hn  = @(m) sqrt(pi/(2*x))*besselh(m+0.5,1,x);
    psi = x*jn(n);
    xi  = x*hn(n);
    % psi_n' = x j_{n-1} - n j_n, xi_n' = x h_{n-1} - n h_n
    dpsi = x*jn(n-1) - n.*jn(n);
    dxi  = x*hn(n-1) - n.*hn(n);
    a = dpsi./dxi;
    b = psi./xi;

    mu = cos(theta(:)');
    pin = zeros(nmax,numel(mu));
    tau = zeros(nmax,numel(mu));
    pin(1,:) = 1;
    tau(1,:) = mu;
    if nmax > 1
        pin(2,:) = 3*mu;
        tau(2,:) = 2*mu.*pin(2,:) - 3*pin(1,:);
    end
    for m = 3:nmax
        pin(m,:) = (2*m-1)/(m-1)*mu.*pin(m-1,:) - m/(m-1)*pin(m-2,:);
        tau(m,:) = m*mu.*pin(m,:) - (m+1)*pin(m-1,:);
    end

    c = (2*n+1)./(n.*(n+1));
    S1 = sum(c.*(a.*pin + b.*tau),1).';
    S2 = sum(c.*(a.*tau + b.*pin),1).';
end
