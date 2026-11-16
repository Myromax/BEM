% Order test: same problem as sphereConvergence, but for increasing
% polynomial degree p = 1..3 of the H1 elements on a few fixed meshes.
%
% Interior Dirichlet problem for the Laplace equation in the unit ball,
% indirect single layer formulation
%
%   V sigma = g on G,   u(x) = int_G sigma(y) / (4*pi*|x-y|) ds_y
%
% with u = x^2 - y^2 + z. Exact density on the unit sphere:
%   sigma = 3*z + 5*(x^2 - y^2).
%
% Errors:
%   errU  max error of u at a few interior points (no geometry error)
%   errS  L2(G_h) error of sigma against the exact density on the sphere,
%         evaluated at the radial projection. For reference only: the
%         exact density on the flat-triangle surface is not the sphere
%         density (charge is thinner in face centres and concentrates
%         towards edges and vertices). p = 1 cannot resolve this and
%         stays close to the smooth sphere density, p >= 2 resolves it, so
%         errS grows from p = 1 to p = 2 and then levels off at the
%         geometry error of the mesh. errU is the measure for p.

close all
clear

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'..','source'));
setupPath

uEx     = @(x) x(:,1).^2 - x(:,2).^2 + x(:,3);
sigmaEx = @(x) 3*x(:,3) + 5*(x(:,1).^2 - x(:,2).^2);   % on |x| = 1

x0 = [0 0 0; 0.3 0.2 -0.1; 0.5 0 0; 0 -0.6 0.3];       % interior points

hs = 1:3;                                              % refinement levels
ps = 1:3;                                              % element degrees
geo = fullfile(here,'sphere.geo');
msh = fullfile(here,'sphere.msh');

res = table();
for i = 1:numel(hs)
    status = system(sprintf('gmsh "%s" -setnumber h %d -2 -format msh2 -o "%s" -v 0', ...
                            geo, hs(i), msh));
    assert(status==0,'sphereOrder:gmsh','gmsh failed for h = %d',hs(i));

    mesh = oBEM.Geometry;
    mesh.load_surface_msh(msh);
    mesh.create_adjacency;

    for p = ps
        fe = oBEM.elements.loadFE(sprintf('H1_2D_Order_%d',p));

        tic
        sl = oBEM.SingleLayer(mesh,fe);
        V = sl.assemble;
        sigma = V\sl.loadVector(uEx);
        t = toc;

        errU = max(abs(sl.potential(sigma,x0)-uEx(x0)));
        errS = l2Error(sl,sigma,sigmaEx);
        res = [res; table(hs(i),p,mesh.Nint,sl.Ndof,errU,errS,t, ...
               'VariableNames',{'h','p','Nint','Ndof','errU','errSigma','time'})]; %#ok<AGROW>
    end
end
disp(res)

figure
for i = 1:numel(hs)
    r = res(res.h==hs(i),:);
    semilogy(r.Ndof,r.errU,'o-','DisplayName',sprintf('h = %d, p = 1..%d',hs(i),ps(end)))
    hold on
end
grid on
set(gca,'XScale','log')
xlabel('number of DOFs')
ylabel('max |u - u_h| at interior points')
legend('Location','southwest')
title('Unit ball, u = x^2 - y^2 + z')

function e = l2Error(sl, sigma, sigmaEx)
% L2(G_h) error of sigma against sigmaEx at the radial projection
    [X,W] = oBEM.SingleLayer.triangleRule(4+sl.fe.degree);
    [c,D,detD] = sl.triGeometry(sl.mesh.el);
    f = sl.evaluate(sigma,X);
    e = 0;
    for q = 1:numel(W)
        y = permute(c + pagemtimes(D,X(q,:)'),[3 1 2]);
        e = e + W(q)*sum((f(:,q) - sigmaEx(y./vecnorm(y,2,2))).^2.*detD(:));
    end
    e = sqrt(e);
end
