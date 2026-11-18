classdef HelmholtzSingleLayer < oBEM.BoundaryOperator
    %HELMHOLTZSINGLELAYER Galerkin matrix of the Helmholtz single layer
    %   V(i,j) = int_G int_G f_i(x) . f_j(y) G_k(x,y) ds_y ds_x,
    %   G_k(x,y) = exp(1i*k*|x-y|) / (4*pi*|x-y|)
    %   (time dependence exp(-1i*omega*t)), on a closed triangulated
    %   surface with flat or curved triangles. f are H1 functions,
    %   H(div)/H(curl) vector fields or their surface divergence/curl, see
    %   oBEM.BoundaryOperator. The Sauter-Schwab quadrature treats the 1/r
    %   singularity; (exp(1i*k*r)-1)/r is smooth. For k = 0 this is
    %   oBEM.SingleLayer.
    %
    %   Example (EFIE parts, see oBEM.EFIE):
    %       fe = oBEM.elements.loadFE('HDiv_2D_Order_0');
    %       Va = oBEM.HelmholtzSingleLayer(mesh,fe,k).assemble;
    %       Vd = oBEM.HelmholtzSingleLayer(mesh,fe,k,'div').assemble;

    properties
        % wavenumber
        k;

        % assembled Ndof x Ndof (complex) single layer matrix
        V;
    end

    methods
        function obj = HelmholtzSingleLayer(mesh, fe, k, field)
        %HELMHOLTZSINGLELAYER operator with wavenumber k for the element fe
        %on mesh; field 'value' (default), 'div' (HDiv) or 'curl' (HCurl)
            if nargin < 4, field = 'value'; end
            obj@oBEM.BoundaryOperator(mesh,fe,field);
            obj.k = k;
        end

        function V = assemble(obj)
        %ASSEMBLE assembles the single layer matrix V
            V = obj.assembleMatrix;
            obj.V = V;
        end

        function [G1,G2] = kernel(obj, d, ~, ~)
        %KERNEL exp(1i*k*|x-y|)/(4*pi*|x-y|) (symmetric)
            r = reshape(vecnorm(d),size(d,2),[]);
            G1 = exp(1i*obj.k*r)./(4*pi*r);
            G2 = G1;
        end

        function u = potential(obj, sigma, x, order)
        %POTENTIAL single layer potential of the density sigma (Ndof x 1)
        %   u(x) = int_G G_k(x,y) sigma(y) ds_y
        %   for points x (N x 3) away from G; N x 3 for vector fields,
        %   N x 1 otherwise. order: Gauss order of the triangle rule
        %   (default 4+p).
            if nargin < 4, order = 4+max(obj.fe.degree,1); end
            [X,W] = obj.triangleRule(order);
            y = obj.geometry(1:obj.mesh.Nint,X);
            fJ = obj.densityTimesJ(sigma,X);                        % m x Nq x Nint

            u = zeros(size(x,1),size(fJ,1));
            chunk = max(1,floor(2e7/(3*obj.mesh.Nint)));            % points per chunk
            for s = 1:chunk:size(x,1)
                c = s:min(s+chunk-1,size(x,1));
                xc = permute(x(c,:),[1 3 2]);                       % nc x 1 x 3
                for q = 1:numel(W)
                    r = vecnorm(xc - permute(y(:,q,:),[2 3 1]),2,3);
                    u(c,:) = u(c,:) + W(q)*(exp(1i*obj.k*r)./(4*pi*r)) ...
                                      *reshape(fJ(:,q,:),size(fJ,1),[]).';
                end
            end
        end

        function g = gradPotential(obj, sigma, x, order)
        %GRADPOTENTIAL gradient of the single layer potential (N x 3)
        %   grad u(x) = int_G (1i*k*r-1) exp(1i*k*r)/(4*pi*r^3) (x-y)
        %               sigma(y) ds_y,  r = |x-y|,
        %   for scalar densities and points x (N x 3) away from G.
        %   order: Gauss order of the triangle rule (default 4+p).
            if nargin < 4, order = 4+max(obj.fe.degree,1); end
            [X,W] = obj.triangleRule(order);
            y = obj.geometry(1:obj.mesh.Nint,X);
            fJ = obj.densityTimesJ(sigma,X);                        % 1 x Nq x Nint
            if size(fJ,1) ~= 1
                error('oBEM:HelmholtzSingleLayer:gradPotential','Only for scalar densities.');
            end

            g = zeros(size(x,1),3);
            chunk = max(1,floor(2e7/(3*obj.mesh.Nint)));            % points per chunk
            for s = 1:chunk:size(x,1)
                c = s:min(s+chunk-1,size(x,1));
                xc = permute(x(c,:),[1 3 2]);                       % nc x 1 x 3
                for q = 1:numel(W)
                    d = xc - permute(y(:,q,:),[2 3 1]);             % nc x Nint x 3
                    r = vecnorm(d,2,3);
                    kr = (1i*obj.k*r-1).*exp(1i*obj.k*r)./(4*pi*r.^3);
                    wq = W(q)*reshape(fJ(1,q,:),[],1);
                    for i = 1:3
                        g(c,i) = g(c,i) + (d(:,:,i).*kr)*wq;
                    end
                end
            end
        end
    end
end
