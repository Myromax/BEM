% Tests for H(curl) and H(div) elements in the boundary operators
% (covariant / contravariant Piola transforms on the surface).
%
% 1) Conformity: for a random discrete field the tangential components
%    (HCurl) or the normal fluxes v.(t x n) through the edges (HDiv) must
%    agree on both sides of every edge, on a curved sphere and on the
%    capacitor plates (sharp edges, two components).
%
% 2) Operators on the unit sphere: spherical harmonics of degree l are
%    eigenfunctions of V (1/(2l+1)) and K (-1/(2(2l+1))). Applied to the
%    components of the tangential fields
%       w1 = grad_G z = e_z - n_z n      (div_G w1 = -2z)
%       w2 = n x grad_G z = (y,-x,0)     (curl_G w2 = n.curl w2 = -2z)
%    this gives
%       <V w1,w1> = 88*pi/45,  <K w1,w1> = -44*pi/45,
%       <V w2,w2> =  8*pi/9,   <K w2,w2> =  -4*pi/9,
%       <V div w1, div w1> = <V curl w2, curl w2> = 16*pi/9.
%    The discrete value is w_h'*A*w_h with the L2 projection w_h of w.
%    The 2D H(div) element is the rotated H(curl) element, so H(div) with
%    w1 and H(curl) with w2 give the same errors.

close all
clear

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'..','source'));
setupPath

%% 1) Conformity
lbl = struct('HCurl','tangential component','HDiv','normal flux');
meshes = {'sphere (o = 2)', loadMesh(fullfile(here,'sphere.geo'),1,2); ...
          'plates (o = 1)', loadMesh(fullfile(here,'..','examples','capacitor3d.geo'),1,1)};
rng(3);
s = [0.2 0.5 0.8];                                     % points on every edge
ds = 1e-6;
for im = 1:size(meshes,1)
    mesh = meshes{im,2};
    for sp = {'HCurl','HDiv'}
        for k = 0:2
            op = oBEM.SingleLayer(mesh,oBEM.elements.loadFE(sprintf('%s_2D_Order_%d',sp{1},k)));
            sig = randn(op.Ndof,1);
            jump = 0;
            size_ = 0;
            for e = 1:mesh.Ned
                val = zeros(2,numel(s));
                for side = 1:2
                    t = mesh.ed2el(e,side);
                    for is = 1:numel(s)
                        [X,Xp,Xm] = edgePoint(mesh.el(t,:),mesh.ed(e,:),s(is),ds);
                        [F,J,~,n] = op.frame(t,X);
                        v = reshape(F,3,2)*reshape(op.refBasis(X),[],2)'*sig(op.dofs(t,:))/J;
                        tg = op.geometry(t,Xp) - op.geometry(t,Xm);
                        tg = tg/norm(tg);
                        if strcmp(sp{1},'HCurl')
                            val(side,is) = v'*tg;
                        else
                            val(side,is) = v'*cross(tg,n);
                        end
                    end
                end
                jump = max(jump,max(abs(diff(val))));
                size_ = max(size_,max(abs(val(:))));
            end
            fprintf('%s %-5s k=%d: max jump of the %s %.1e (relative %.1e)\n', ...
                    meshes{im,1}, sp{1}, k, lbl.(sp{1}), jump, jump/size_);
        end
    end
end

%% 2) Operators on the unit sphere
nrm = @(x) x./vecnorm(x,2,2);
w1 = @(x) [zeros(size(x,1),2) ones(size(x,1),1)] - nrm(x).*(nrm(x)*[0;0;1]);
w2 = @(x) cross(nrm(x),repmat([0 0 1],size(x,1),1),2);
cases = {'HDiv', 'value','SL','w1',88*pi/45
         'HDiv', 'div',  'SL','w1',16*pi/9
         'HDiv', 'value','DL','w1',-44*pi/45
         'HCurl','value','SL','w2',8*pi/9
         'HCurl','curl', 'SL','w2',16*pi/9
         'HCurl','value','DL','w2',-4*pi/9};
fields = struct('w1',w1,'w2',w2);

res = table();
for h = 1:3
    mesh = loadMesh(fullfile(here,'sphere.geo'),h,2);
    for k = 0:1
        for c = 1:size(cases,1)
            fe = oBEM.elements.loadFE(sprintf('%s_2D_Order_%d',cases{c,1},k));
            pv = oBEM.SingleLayer(mesh,fe);
            wh = pv.mass\pv.loadVector(fields.(cases{c,4}));
            if strcmp(cases{c,3},'SL')
                A = oBEM.SingleLayer(mesh,fe,cases{c,2}).assemble;
            else
                A = oBEM.DoubleLayer(mesh,fe,cases{c,2}).assemble;
            end
            E = wh'*A*wh;
            res = [res; table(h,k,string(cases{c,1}),string(cases{c,2}),string(cases{c,3}), ...
                   string(cases{c,4}),numel(wh),E,cases{c,5},abs(E-cases{c,5})/abs(cases{c,5}), ...
                   'VariableNames',{'h','k','space','field','operator','w','Ndof','value','exact','relErr'})]; %#ok<AGROW>
        end
    end
end
disp(res)

function mesh = loadMesh(geo, h, o)
% mesh a .geo file with refinement level h and geometry order o
    msh = [geo(1:end-4) '.msh'];
    status = system(sprintf('gmsh "%s" -setnumber h %d -setnumber o %d -2 -format msh2 -o "%s" -v 0', ...
                            geo, h, o, msh));
    assert(status==0,'vectorSpacesTest:gmsh','gmsh failed for %s',geo);
    mesh = oBEM.Geometry;
    mesh.load_surface_msh(msh);
    mesh.create_adjacency;
end

function [X,Xp,Xm] = edgePoint(E, pq, s, ds)
% reference point at parameter s on the edge pq (global nodes, p<q) of the
% element with nodes E, and two neighbouring points along the edge
    lam = zeros(1,3);
    lam(E==pq(1)) = 1-s;
    lam(E==pq(2)) = s;
    X = lam(2:3);
    d = zeros(1,3);
    d(E==pq(1)) = -ds;
    d(E==pq(2)) = ds;
    Xp = X + d(2:3);
    Xm = X - d(2:3);
end
