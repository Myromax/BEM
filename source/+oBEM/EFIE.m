classdef EFIE < handle
    %EFIE electric field integral equation for perfectly conducting bodies
    %   Time-harmonic fields with exp(-1i*omega*t), wavenumber k and
    %   impedance eta = sqrt(mu/epsilon) of the surrounding medium. The
    %   scattered field of the surface current j is
    %       E_s = 1i*k*eta * ( A + grad(Phi)/k^2 ),
    %       A = int_G G_k j ds,  Phi = int_G G_k div_G j ds,
    %   with G_k = exp(1i*k*r)/(4*pi*r). n x (E_inc + E_s) = 0 on G gives,
    %   tested with v in H(div) (RWG for HDiv_2D_Order_0),
    %       1i*k*eta * ( <V_k j, v> - <V_k div j, div v>/k^2 ) = -<E_inc, v>.
    %   The EFIE has spurious resonances at the interior (cavity)
    %   resonances of the body, e.g. k*a = 2.744, 3.870, 4.493 for a
    %   sphere of radius a.
    %
    %   Example:
    %       fe = oBEM.elements.loadFE('HDiv_2D_Order_0');
    %       efie = oBEM.EFIE(mesh,fe,k);
    %       efie.assemble;
    %       efie.solve(@(x) [1 0 0].*exp(1i*k*x(:,3)));   % plane wave
    %       F = efie.farField(directions);

    properties
        % oBEM.Geometry of the closed surface of the body
        mesh;

        % H(div) element of the current
        fe;

        % wavenumber and impedance of the surrounding medium
        k;
        eta = 376.730313668;                % free space

        % Helmholtz single layer operators for the current and its
        % surface divergence
        Va;
        Vd;

        % system matrix 1i*k*eta*(Va - Vd/k^2)
        Z;

        % coefficients of the surface current j
        j;
    end

    methods
        function obj = EFIE(mesh, fe, k, eta)
            if ~isa(fe,'oBEM.elements.HDivElement')
                error('oBEM:EFIE:element','The EFIE needs an H(div) element.');
            end
            obj.mesh = mesh;
            obj.fe = fe;
            obj.k = k;
            if nargin > 3
                obj.eta = eta;
            end
            obj.Va = oBEM.HelmholtzSingleLayer(mesh,fe,k,'value');
            obj.Vd = oBEM.HelmholtzSingleLayer(mesh,fe,k,'div');
        end

        function Z = assemble(obj)
        %ASSEMBLE system matrix Z = 1i*k*eta*(Va - Vd/k^2)
            Z = 1i*obj.k*obj.eta*(obj.Va.assemble - obj.Vd.assemble/obj.k^2);
            obj.Z = Z;
        end

        function j = solve(obj, Einc)
        %SOLVE surface current for the incident field Einc, a function
        %handle returning the N x 3 complex field at N x 3 points
            if isempty(obj.Z)
                obj.assemble;
            end
            j = obj.Z\(-obj.Va.loadVector(Einc));
            obj.j = j;
        end

        function F = farField(obj, dirs, order)
        %FARFIELD far field pattern F (N x 3) in the unit directions dirs
        %(N x 3): E_s(r*dir) = exp(1i*k*r)/r * F(dir) + O(1/r^2),
        %   F = -1i*k*eta/(4*pi) * dir x (dir x int_G j exp(-1i*k*dir.y) ds_y)
        %order: Gauss order of the triangle rule (default 6).
            if nargin < 3, order = 6; end
            [X,W] = obj.Va.triangleRule(order);
            y = obj.Va.geometry(1:obj.mesh.Nint,X);                 % 3 x Nq x Nint
            fJ = obj.Va.densityTimesJ(obj.j,X);                     % 3 x Nq x Nint
            y = reshape(y,3,[]);
            fJ = reshape(fJ.*reshape(W,1,[]),3,[]);
            Jt = exp(-1i*obj.k*dirs*y)*fJ.';                        % N x 3
            F = -1i*obj.k*obj.eta/(4*pi)*cross(dirs,cross(dirs,Jt,2),2);
        end

        function s = rcs(obj, dirs, E0)
        %RCS bistatic radar cross section 4*pi*|F|^2/|E0|^2 in the unit
        %directions dirs (N x 3) for the incident amplitude E0 (default 1)
            if nargin < 3, E0 = 1; end
            s = 4*pi*sum(abs(obj.farField(dirs)).^2,2)/abs(E0)^2;
        end

        function E = scatteredField(obj, x, order)
        %SCATTEREDFIELD scattered electric field E_s (N x 3) at points x
        %(N x 3) away from the surface. order: Gauss order of the triangle
        %rule (default 4+p).
            if nargin < 3, order = 4+max(obj.fe.degree,1); end
            A = obj.Va.potential(obj.j,x,order);
            gradPhi = obj.Vd.gradPotential(obj.j,x,order);
            E = 1i*obj.k*obj.eta*(A + gradPhi/obj.k^2);
        end
    end
end
