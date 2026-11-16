% Convergence test: interior Dirichlet problem for the Laplace equation in
% the unit ball, indirect single layer formulation
%
%   V sigma = g on G,   u(x) = int_G sigma(y) / (4*pi*|x-y|) ds_y
%
% with the harmonic function u = x^2 - y^2 + z and g = u on G.
% On the unit sphere the spherical harmonics of degree l are
% eigenfunctions of V with eigenvalue 1/(2l+1), so the exact density is
%   sigma = 3*z + 5*(x^2 - y^2).
%
% Errors:
%   errU  max error of u at a few interior points (no geometry error:
%         u solves the Dirichlet problem on the polyhedral mesh as well)
%   errS  L2(G_h) error of sigma against the exact density on the sphere,
%         evaluated at the radial projection (includes the geometry error)
%
% Meshes are created with gmsh from sphere.geo; the refinement level h is
% passed with -setnumber as in the oFEM examples.

close all
clear

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'..','source'));
setupPath

uEx     = @(x) x(:,1).^2 - x(:,2).^2 + x(:,3);
sigmaEx = @(x) 3*x(:,3) + 5*(x(:,1).^2 - x(:,2).^2);   % on |x| = 1

x0 = [0 0 0; 0.3 0.2 -0.1; 0.5 0 0; 0 -0.6 0.3];       % interior points

hs = 1:4;                                              % refinement levels
geo = fullfile(here,'sphere.geo');
msh = fullfile(here,'sphere.msh');

fe = oBEM.elements.loadFE('H1_2D_Order_1');

[N, hmax, errU, errS, t] = deal(zeros(numel(hs),1));
for i = 1:numel(hs)
    status = system(sprintf('gmsh "%s" -setnumber h %d -2 -format msh2 -o "%s" -v 0', ...
                            geo, hs(i), msh));
    assert(status==0,'sphereConvergence:gmsh','gmsh failed for h = %d',hs(i));

    mesh = oBEM.Geometry;
    mesh.load_surface_msh(msh);
    mesh.create_adjacency;

    tic
    sl = oBEM.SingleLayer(mesh,fe);
    V = sl.assemble;
    sigma = V\sl.loadVector(uEx);
    t(i) = toc;

    N(i) = mesh.Nco;
    hmax(i) = max(vecnorm(mesh.co(:,:,mesh.ed(:,1))-mesh.co(:,:,mesh.ed(:,2))));
    errU(i) = max(abs(sl.potential(sigma,x0)-uEx(x0)));
    errS(i) = l2Error(sl,sigma,sigmaEx);
end

rateU = [NaN; log(errU(1:end-1)./errU(2:end))./log(hmax(1:end-1)./hmax(2:end))];
rateS = [NaN; log(errS(1:end-1)./errS(2:end))./log(hmax(1:end-1)./hmax(2:end))];
disp(table(hs(:),N,hmax,errU,rateU,errS,rateS,t, ...
     'VariableNames',{'h','Nco','hmax','errU','rateU','errSigma','rateSigma','time'}));

figure
loglog(hmax,errU,'o-',hmax,errS,'s-')
grid on
xlabel('h_{max}')
ylabel('error')
legend('max |u - u_h| at interior points','||\sigma - \sigma_h||_{L^2}','Location','southeast')
title('Unit ball, u = x^2 - y^2 + z')

function e = l2Error(sl, sigma, sigmaEx)
% L2(G_h) error of the nodal density against sigmaEx at the radial projection
    [X,W] = oBEM.SingleLayer.triangleRule(5);
    [c,D,detD] = sl.triGeometry(sl.mesh.el);
    s = sigma(sl.mesh.el);
    e = 0;
    for q = 1:numel(W)
        y = permute(c + pagemtimes(D,X(q,:)'),[3 1 2]);
        d = s*sl.fe.phi{1}(X(q,1),X(q,2))' - sigmaEx(y./vecnorm(y,2,2));
        e = e + W(q)*sum(d.^2.*detD(:));
    end
    e = sqrt(e);
end
