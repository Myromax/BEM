% Tests for the double layer operator oBEM.DoubleLayer.
%
% 1) Gauss' integral: int_G dG/dn_y(x,y) ds_y = -1/2 for x on a closed
%    surface (almost everywhere, also on flat triangles), so in Galerkin
%    form K*1 = -M*1/2 with the mass matrix M. The constant 1 has the
%    coefficients 1 on the nodes and 0 on the edge/interior functions of
%    the hierarchical basis. The error only contains quadrature errors.
%
% 2) Direct formulation of the interior Dirichlet problem in the unit ball
%    for the harmonic function u = x^2 - y^2 + z:
%       V t = (M/2 + K) g,   g = L2 projection of u on G_h,
%    t approximates the Neumann data du/dn. Errors:
%       errU  max error of the representation u = V~ t - W g at interior
%             points
%       errT  L2(G_h) error of t against grad(u).n_h, the exact Neumann
%             data on the meshed surface G_h (n_h its normal). On flat
%             triangles n_h jumps across the edges, which continuous
%             elements cannot follow, so errT converges slowly for o = 1.

close all
clear

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'..','source'));
setupPath

%% 1) Gauss' integral K*1 = -M*1/2
geos = {'sphere',2,1; 'sphere',2,2; 'torus',2,1; 'torus',2,2};    % name, h, o
gauss = table();
for k = 1:size(geos,1)
    mesh = loadMesh(here,geos{k,:});
    for p = 1:3
        dl = oBEM.DoubleLayer(mesh,oBEM.elements.loadFE(sprintf('H1_2D_Order_%d',p)));
        K = dl.assemble;
        M = dl.mass;
        one = [ones(mesh.Nco,1); zeros(dl.Ndof-mesh.Nco,1)];
        err = norm(K*one + M*one/2)/norm(M*one/2);
        gauss = [gauss; table(string(geos{k,1}),geos{k,3},p,mesh.Nint,err, ...
                 'VariableNames',{'geometry','o','p','Nint','relErr'})]; %#ok<AGROW>
    end
end
disp(gauss)

%% 2) Direct method, interior Dirichlet problem in the unit ball
uEx    = @(x) x(:,1).^2 - x(:,2).^2 + x(:,3);
gradU  = @(x) [2*x(:,1), -2*x(:,2), ones(size(x,1),1)];
x0 = [0 0 0; 0.3 0.2 -0.1; 0.5 0 0; 0 -0.6 0.3];       % interior points

res = table();
for o = 1:2
    for h = 1:3
        mesh = loadMesh(here,'sphere',h,o);
        hmax = max(vecnorm(mesh.co(:,:,mesh.ed(:,1))-mesh.co(:,:,mesh.ed(:,2))));
        for p = 1:2
            fe = oBEM.elements.loadFE(sprintf('H1_2D_Order_%d',p));
            tic
            sl = oBEM.SingleLayer(mesh,fe);
            dl = oBEM.DoubleLayer(mesh,fe);
            V = sl.assemble;
            K = dl.assemble;
            M = dl.mass;
            g = M\dl.loadVector(uEx);
            t = V\((M/2 + K)*g);
            time = toc;

            errU = max(abs(sl.potential(t,x0) - dl.potential(g,x0) - uEx(x0)));
            errT = neumannError(dl,t,gradU);
            res = [res; table(o,p,h,mesh.Nint,dl.Ndof,hmax,errU,errT,time, ...
                   'VariableNames',{'o','p','h','Nint','Ndof','hmax','errU','errT','time'})]; %#ok<AGROW>
        end
    end
end

% convergence rates in h for every (o,p)
res.rateU = NaN(height(res),1);
res.rateT = NaN(height(res),1);
for o = 1:2
    for p = 1:2
        k = find(res.o==o & res.p==p);
        lh = log(res.hmax(k(1:end-1))./res.hmax(k(2:end)));
        res.rateU(k(2:end)) = log(res.errU(k(1:end-1))./res.errU(k(2:end)))./lh;
        res.rateT(k(2:end)) = log(res.errT(k(1:end-1))./res.errT(k(2:end)))./lh;
    end
end
disp(res)

function mesh = loadMesh(here, name, h, o)
% mesh tests/<name>.geo with refinement level h and geometry order o
    geo = fullfile(here,[name '.geo']);
    msh = fullfile(here,[name '.msh']);
    status = system(sprintf('gmsh "%s" -setnumber h %d -setnumber o %d -2 -format msh2 -o "%s" -v 0', ...
                            geo, h, o, msh));
    assert(status==0,'doubleLayerTest:gmsh','gmsh failed for %s, h = %d, o = %d',name,h,o);
    mesh = oBEM.Geometry;
    mesh.load_surface_msh(msh);
    mesh.create_adjacency;
end

function e = neumannError(op, t, gradU)
% L2(G_h) error of t against grad(u).n_h with the normal n_h of G_h
    [X,W] = oBEM.BoundaryOperator.triangleRule(4+op.fe.degree);
    [y,J,N] = op.geometry(1:op.mesh.Nint,X);
    f = op.evaluate(t,X);
    e = 0;
    for q = 1:numel(W)
        yq = permute(y(:,q,:),[3 1 2]);
        nq = permute(N(:,q,:),[3 1 2])./J(q,:)';
        e = e + W(q)*sum((f(:,q) - sum(gradU(yq).*nq,2)).^2.*J(q,:)');
    end
    e = sqrt(e);
end
