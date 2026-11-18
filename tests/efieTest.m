% Tests for the EFIE (oBEM.EFIE): plane wave scattering by a perfectly
% conducting unit sphere, compared with the Mie series.
%
% Incident field E_inc = x_hat*exp(1i*k*z). Errors:
%   errF   relative L2 error of the complex far field over theta in the
%          E-plane (phi = 0, F_theta) and the H-plane (phi = 90, F_phi)
%          against oBEM.tools.miePECSphere
%   errB   relative error of the backscattering RCS
%   errIn  max |E_s + E_inc| / |E_inc| at points inside the sphere
%          (extinction theorem: the total field vanishes inside)
% The wavenumbers stay below the first interior resonance of the sphere
% (k*a = 2.744), where the EFIE is not uniquely solvable.
% Element orders: 0 = Raviart-Thomas (RWG), 1 = BDM1, 2 = BDM2. The EFIE
% accuracy is limited by the approximation of div j: BDM1 has piecewise
% constant divergences like RT0 and is not more accurate, BDM2 is the
% first order with linear divergences.

close all
clear

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'..','source'));
setupPath

th = linspace(0,pi,37)';
dirE = [sin(th) 0*th cos(th)];                       % E-plane directions
thE  = [cos(th) 0*th -sin(th)];                      % theta unit vectors
dirH = [0*th sin(th) cos(th)];                       % H-plane directions
phH  = repmat([-1 0 0],numel(th),1);                 % phi unit vectors
xIn  = [0 0 0; 0.3 -0.2 0.1; -0.4 0.1 0.5; 0 0.6 -0.3];

cfg = [1 2 0; 2 2 0; 2 2 1; 2 2 2];                  % o, k, element order
res = table();
for i = 1:size(cfg,1)
    o = cfg(i,1); k = cfg(i,2); q = cfg(i,3);
    hs = 1:3;
    if q > 0
        hs = 1:2;
    end
    [S1,S2] = oBEM.tools.miePECSphere(k,th);
    [~,Sb] = oBEM.tools.miePECSphere(k,pi);
    Einc = @(x) [1 0 0].*exp(1i*k*x(:,3));
    for h = hs
        mesh = loadMesh(here,h,o);
        tic
        efie = oBEM.EFIE(mesh,oBEM.elements.loadFE(sprintf('HDiv_2D_Order_%d',q)),k);
        efie.assemble;
        efie.solve(Einc);
        t = toc;

        FE = sum(efie.farField(dirE).*thE,2);
        FH = sum(efie.farField(dirH).*phH,2);
        errF = norm([FE - 1i/k*S2; FH + 1i/k*S1])/norm([S2; S1]/k);
        sb = 4*pi*abs(Sb)^2/k^2;
        errB = abs(efie.rcs([0 0 -1]) - sb)/sb;
        errIn = max(vecnorm(efie.scatteredField(xIn) + Einc(xIn),2,2));

        res = [res; table(o,k,q,h,mesh.Nint,numel(efie.j),errF,errB,errIn,t, ...
               'VariableNames',{'o','k','order','h','Nint','Ndof','errF','errB','errIn','time'})]; %#ok<AGROW>
    end
end
disp(res)

function mesh = loadMesh(here, h, o)
% unit sphere from tests/sphere.geo, refinement level h, geometry order o
    geo = fullfile(here,'sphere.geo');
    msh = fullfile(here,'sphere.msh');
    status = system(sprintf('gmsh "%s" -setnumber h %d -setnumber o %d -2 -format msh2 -o "%s" -v 0', ...
                            geo, h, o, msh));
    assert(status==0,'efieTest:gmsh','gmsh failed for h = %d, o = %d',h,o);
    mesh = oBEM.Geometry;
    mesh.load_surface_msh(msh);
    mesh.create_adjacency;
end
