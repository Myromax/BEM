% Curved elements: flat (o = 1) and curved (o = 2, 3) triangles on the
% unit sphere, combined with element degrees p = 1..3.
%
% Interior Dirichlet problem for the Laplace equation in the unit ball,
% indirect single layer formulation
%
%   V sigma = g on G,   u(x) = int_G sigma(y) / (4*pi*|x-y|) ds_y
%
% Errors:
%   errU  u = x^2 - y^2 + z: max error of u at a few interior points
%         (no geometry error, u solves the problem on G_h as well)
%   errS  same problem: L2(G_h) error of sigma against the exact density
%         on the sphere, sigma = 3*z + 5*(x^2 - y^2), at the radial
%         projection; contains the geometry error of G_h
%   errC  u = 1: relative error of the capacity C = int_G sigma against
%         the sphere value 4*pi (sigma = 1); contains the geometry error
%
% Meshes are created with gmsh from sphere.geo; refinement level h and
% geometry order o are passed with -setnumber.

close all
clear

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'..','source'));
setupPath

uEx     = @(x) x(:,1).^2 - x(:,2).^2 + x(:,3);
sigmaEx = @(x) 3*x(:,3) + 5*(x(:,1).^2 - x(:,2).^2);   % on |x| = 1
one     = @(x) ones(size(x,1),1);

x0 = [0 0 0; 0.3 0.2 -0.1; 0.5 0 0; 0 -0.6 0.3];       % interior points

hs = 1:3;                                              % refinement levels
os = 1:3;                                              % geometry orders
ps = 1:3;                                              % element degrees
geo = fullfile(here,'sphere.geo');
msh = fullfile(here,'sphere.msh');

res = table();
for h = hs
    for o = os
        status = system(sprintf('gmsh "%s" -setnumber h %d -setnumber o %d -2 -format msh2 -o "%s" -v 0', ...
                                geo, h, o, msh));
        assert(status==0,'sphereCurved:gmsh','gmsh failed for h = %d, o = %d',h,o);

        mesh = oBEM.Geometry;
        mesh.load_surface_msh(msh);
        mesh.create_adjacency;

        for p = ps
            fe = oBEM.elements.loadFE(sprintf('H1_2D_Order_%d',p));

            tic
            sl = oBEM.SingleLayer(mesh,fe);
            V = sl.assemble;
            sigma = V\sl.loadVector(uEx);
            b1 = sl.loadVector(one);
            C = b1'*(V\b1);
            t = toc;

            errU = max(abs(sl.potential(sigma,x0)-uEx(x0)));
            errS = l2Error(sl,sigma,sigmaEx);
            errC = abs(C-4*pi)/(4*pi);
            res = [res; table(h,o,p,mesh.Nint,sl.Ndof,errU,errS,errC,t, ...
                   'VariableNames',{'h','o','p','Nint','Ndof','errU','errSigma','errC','time'})]; %#ok<AGROW>
        end
    end
end
disp(res)

figure
tiledlayout(1,3)
for err = {'errU','errSigma','errC'}
    nexttile
    for o = os
        for p = ps
            r = res(res.o==o & res.p==p,:);
            loglog(r.Ndof,r.(err{1}),'o-','DisplayName',sprintf('o = %d, p = %d',o,p))
            hold on
        end
    end
    grid on
    xlabel('number of DOFs')
    title(err{1})
end
legend('Location','eastoutside')

function e = l2Error(sl, sigma, sigmaEx)
% L2(G_h) error of sigma against sigmaEx at the radial projection
    [X,W] = oBEM.SingleLayer.triangleRule(4+sl.fe.degree);
    [y,J] = sl.geometry(1:sl.mesh.Nint,X);
    f = sl.evaluate(sigma,X);
    e = 0;
    for q = 1:numel(W)
        yq = permute(y(:,q,:),[3 1 2]);
        e = e + W(q)*sum((f(:,q) - sigmaEx(yq./vecnorm(yq,2,2))).^2.*J(q,:)');
    end
    e = sqrt(e);
end
