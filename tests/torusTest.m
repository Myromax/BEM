% h, p and geometry-order test on a torus (major radius R = 1, minor
% radius r = 0.4): curved everywhere, with positive and negative Gaussian
% curvature, non-convex and of genus 1.
%
% Interior Dirichlet problem for the Laplace equation inside the torus,
% indirect single layer formulation
%
%   V sigma = g on G,   u(x) = int_G sigma(y) / (4*pi*|x-y|) ds_y
%
% with the harmonic function u(x) = 1/|x - s| + x*y, s = (0,0,0) the
% centre of the hole (outside the torus body), and g = u on G_h.
%
% Errors:
%   errU     max error of u at interior points. u is harmonic inside any
%            surface around the body, so the exact value is known on the
%            meshed surface G_h too: errU is the pure discretisation error.
%   errArea  relative area error of G_h against 4*pi^2*R*r: the geometry
%            error of flat (o = 1) and curved (o = 2, 3) triangles.
%
% Meshes are created with gmsh from torus.geo; refinement level h and
% geometry order o are passed with -setnumber. The full run takes several
% minutes; reduce hs, os or ps for a quick check.

close all
clear

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'..','source'));
setupPath

R = 1;
r = 0.4;
s = [0 0 0];
uEx = @(x) 1./vecnorm(x-s,2,2) + x(:,1).*x(:,2);

% interior points, 0.15 to 0.4 away from the surface
x0 = [1 0 0; 0 -1.2 0.1; -0.7 -0.7 -0.15; 0.5 0.75 0.2; -1.25 0 0];
dSurf = r - sqrt((vecnorm(x0(:,1:2),2,2)-R).^2 + x0(:,3).^2);
assert(all(dSurf >= 0.15),'torusTest:points','Interior points too close to the surface.');

hs = 1:3;                                              % refinement levels
os = 1:3;                                              % geometry orders
ps = 1:3;                                              % element degrees
geo = fullfile(here,'torus.geo');
msh = fullfile(here,'torus.msh');

res = table();
for o = os
    for h = hs
        status = system(sprintf('gmsh "%s" -setnumber h %d -setnumber o %d -2 -format msh2 -o "%s" -v 0', ...
                                geo, h, o, msh));
        assert(status==0,'torusTest:gmsh','gmsh failed for h = %d, o = %d',h,o);

        mesh = oBEM.Geometry;
        mesh.load_surface_msh(msh);
        mesh.create_adjacency;
        hmax = max(vecnorm(mesh.co(:,:,mesh.ed(:,1))-mesh.co(:,:,mesh.ed(:,2))));

        for p = ps
            fe = oBEM.elements.loadFE(sprintf('H1_2D_Order_%d',p));

            tic
            sl = oBEM.SingleLayer(mesh,fe);
            V = sl.assemble;
            sigma = V\sl.loadVector(uEx);
            t = toc;

            errU = max(abs(sl.potential(sigma,x0)-uEx(x0)));
            [X,W] = sl.triangleRule(10);
            [~,J] = sl.geometry(1:mesh.Nint,X);
            errArea = abs(sum(W'*J)-4*pi^2*R*r)/(4*pi^2*R*r);

            res = [res; table(o,p,h,mesh.Nint,sl.Ndof,hmax,errArea,errU,t, ...
                   'VariableNames',{'o','p','h','Nint','Ndof','hmax','errArea','errU','time'})]; %#ok<AGROW>
        end
    end
end

% convergence rates in h for every (o,p)
res.rateU = NaN(height(res),1);
for o = os
    for p = ps
        k = find(res.o==o & res.p==p);
        res.rateU(k(2:end)) = log(res.errU(k(1:end-1))./res.errU(k(2:end))) ...
                           ./log(res.hmax(k(1:end-1))./res.hmax(k(2:end)));
    end
end
disp(sortrows(res,{'o','p','h'}))

figure
tiledlayout(1,numel(os))
for o = os
    nexttile
    for p = ps
        k = res.o==o & res.p==p;
        loglog(res.Ndof(k),res.errU(k),'o-','DisplayName',sprintf('p = %d',p))
        hold on
    end
    grid on
    xlabel('number of DOFs')
    ylabel('max |u - u_h| at interior points')
    title(sprintf('geometry order o = %d',o))
    legend('Location','southwest')
end
