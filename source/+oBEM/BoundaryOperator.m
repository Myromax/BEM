classdef (Abstract) BoundaryOperator < handle
    %BOUNDARYOPERATOR Galerkin discretisation of a boundary integral operator
    %   A(i,j) = int_G int_G f_i(x) . k(x,y) f_j(y) ds_y ds_x
    %   on closed triangulated surfaces in 3D with flat or curved triangles
    %   (mesh.geoOrder 1-3). Subclasses provide the kernel k, e.g.
    %   oBEM.SingleLayer and oBEM.DoubleLayer.
    %
    %   Function spaces (fe) and the quantity f of the basis that enters
    %   the integrals (field):
    %     H1Element     field 'value': scalar functions phi
    %     HDivElement   field 'value': tangential vector fields, mapped
    %                   with the contravariant Piola transform
    %                   phi = o/J * Dk*phi_ref (normal traces continuous)
    %                   field 'div': surface divergence o/J * div phi_ref
    %     HCurlElement  field 'value': tangential vector fields, mapped
    %                   with the covariant Piola transform
    %                   phi = Dk*inv(Dk'*Dk)*phi_ref (tangential traces
    %                   continuous)
    %                   field 'curl': surface curl n.curl phi = o/J * curl
    %                   phi_ref with the outer normal n
    %   Dk = [dx/du, dx/dv] (3x2), J = |dx/du x dx/dv| and o = elOrient
    %   (+1/-1) makes o/J the signed determinant w.r.t. the outer normal.
    %   Vector fields are multiplied component-wise (f_i(x) . f_j(y)).
    %
    %   Pairs of elements are integrated depending on how they touch:
    %   identical, common edge, common vertex: Sauter-Schwab transformations
    %   disjoint: product of triangle rules, see simplexRule
    %
    %   Degrees of freedom: node functions (H1) 1..Nco, then the edge
    %   functions of every edge, then the interior functions of every
    %   element, see dofs. The node order of the elements (sorted by
    %   create_adjacency) fixes the orientation of the edge functions.

    properties
        % oBEM.Geometry of a closed surface, create_adjacency must have run
        mesh;

        % element on the reference triangle (0,0),(1,0),(0,1):
        % oBEM.elements.H1Element, HCurlElement or HDivElement
        fe;

        % 'H1', 'HCurl' or 'HDiv', from the class of fe
        space;

        % quantity of the basis in the integrals: 'value', 'div' (HDiv)
        % or 'curl' (HCurl)
        field;

        % quadrature orders, set from the element degree p in the
        % constructor. same, edge, vertex: Gauss order per direction of the
        % 4D Sauter-Schwab rules. disjoint: polynomial degree on each
        % triangle, see simplexRule.
        order;

        % (Nint, DOFsPerElement) local to global DOF map
        dofs;

        % number of global DOFs
        Ndof;

        % (3, nN, Nint) coordinates of the geometry nodes of every element
        nodes;
    end

    properties (SetAccess = protected)
        % true if k(x,y) = k(y,x); otherwise both orders are integrated
        symmetric = true;

        % true if the kernel needs the normals at x and y
        needsNormals = false;
    end

    methods (Abstract)
        % kernel values G1 = k(x,y) and (if not symmetric) G2 = k(y,x),
        % each Nq x nc, for d = x - y (3 x Nq x nc) and the unit outer
        % normals nx, ny (3 x Nq x nc, empty unless needsNormals)
        [G1,G2] = kernel(obj, d, nx, ny)
    end

    methods
        function obj = BoundaryOperator(mesh, fe, field)
            if nargin < 3, field = 'value'; end
            obj.mesh = mesh;
            obj.fe = fe;
            if isa(fe,'oBEM.elements.HCurlElement')
                obj.space = 'HCurl';
            elseif isa(fe,'oBEM.elements.HDivElement')
                obj.space = 'HDiv';
            else
                obj.space = 'H1';
            end
            valid = struct('H1',{{'value'}},'HCurl',{{'value','curl'}},'HDiv',{{'value','div'}});
            if ~any(strcmp(field,valid.(obj.space)))
                error('oBEM:BoundaryOperator:field', ...
                      'Field ''%s'' is not available for %s elements.',field,obj.space);
            end
            obj.field = field;

            if isempty(mesh.ed2el)
                mesh.create_adjacency;
            end
            p = max(fe.degree,1);
            % disjoint: symmetric triangle rules (degree <= 7) are accurate
            % enough for p <= 2; p = 3 needs degree 10 (Duffy rule), see
            % tests/sphereCurved and tests/torusTest
            if p <= 2
                dDisj = 5+p;
            else
                dDisj = 2*p+4;
            end
            obj.order = struct('same',4+p,'edge',4+p,'vertex',4+p,'disjoint',dDisj);
            obj.createDOFs;

            co = double(mesh.co);
            obj.nodes = reshape(co(:,:,mesh.elGeo'),3,size(mesh.elGeo,2),[]);
        end

        function createDOFs(obj)
        %CREATEDOFS local to global DOF map in the order of the basis:
        %   node functions (3, H1 only), edge functions (degree outer,
        %   local edge 1-2, 1-3, 2-3 inner), then the interior functions
            m = obj.mesh;
            nV = obj.fe.nodeDOFs;
            nE = obj.fe.edgeDOFs;
            nI = obj.fe.DOFsPerElement-3*nV-3*nE;

            D = zeros(m.Nint,0);
            if nV > 0
                D = m.el;
            end
            for i = 0:nE-1
                D = [D, nV*m.Nco + (m.el2ed-1)*nE + i+1]; %#ok<AGROW>
            end
            if nI > 0
                D = [D, nV*m.Nco + m.Ned*nE + (0:m.Nint-1)'*nI + (1:nI)];
            end
            obj.dofs = D;
            obj.Ndof = nV*m.Nco + m.Ned*nE + m.Nint*nI;
        end

        function A = assembleMatrix(obj)
        %ASSEMBLEMATRIX assembles the Ndof x Ndof matrix from all four
        %pair types
            A = zeros(obj.Ndof);

            [B,Ei,Ej] = obj.sameElement;
            A = obj.addBlocks(A,B,Ei,Ej);

            % each unordered pair appears once: add (i,j) and (j,i)
            for f = {@obj.sameEdge, @obj.sameVertex, @obj.disjoint}
                [B,Ei,Ej,Bt] = f{1}();
                A = obj.addBlocks(A,B,Ei,Ej);
                A = obj.addBlocks(A,pagetranspose(Bt),Ej,Ei);
            end
        end

        function [A,Ei,Ej] = sameElement(obj, order)
        %SAMEELEMENT blocks for identical pairs i=j (6 Sauter-Schwab maps)
        %   Rows of A(:,:,p) belong to the DOFs Ei(p,:), columns to Ej(p,:).
            if nargin < 2, order = obj.order.same; end
            t = (1:obj.mesh.Nint)';
            R = obj.mesh.el;

            % (x1,x2,y1,y2) = xi * m_k * [1; eta1; eta1*eta2; eta1*eta2*eta3]
            m = cat(3, [1  0  0  0; 1 -1  1  0; 1  0  0 -1; 1 -1  0  0], ...
                       [1  0  0 -1; 1 -1  0  0; 1  0  0  0; 1 -1  1  0], ...
                       [1  0  0  0; 0  1 -1  1; 1  0 -1  0; 0  1 -1  0], ...
                       [1  0 -1  0; 0  1 -1  0; 1  0  0  0; 0  1 -1  1], ...
                       [1  0  0 -1; 0  1  0 -1; 1  0  0  0; 0  1 -1  0], ...
                       [1  0  0  0; 0  1 -1  0; 1  0  0 -1; 0  1  0 -1]);

            [w,l] = oBEM.tools.tensorQuad(4,order);
            xi = l(:,1); e1 = l(:,2); e2 = l(:,3); e3 = l(:,4);
            s = xi.*[ones(size(xi)), e1, e1.*e2, e1.*e2.*e3];

            P = zeros(6*numel(w),4);
            for k = 1:6
                P((k-1)*numel(w)+(1:numel(w)),:) = s*m(:,:,k)';
            end
            W = repmat(w.*xi.^3.*e1.^2.*e2,6,1);

            A = obj.pairIntegral(t,t,R,R,P,W);
            Ei = obj.dofs(t,:);
            Ej = Ei;
        end

        function [A,Ei,Ej,At] = sameEdge(obj, order)
        %SAMEEDGE blocks for pairs sharing one edge (5 Sauter-Schwab maps)
        %   Rows of A(:,:,p) belong to the DOFs Ei(p,:), columns to Ej(p,:).
        %   At: the same pairs with k(y,x), see pairIntegral.
            if nargin < 2, order = obj.order.edge; end
            pairs = obj.mesh.ed2el;
            Np = size(pairs,1);
            Ri = obj.mesh.el(pairs(:,1),:);
            Rj = obj.mesh.el(pairs(:,2),:);

            % reorder: Ri = [p q r], Rj = [p q s] with (p,q) the shared edge
            shared = Ri==Rj(:,1) | Ri==Rj(:,2) | Ri==Rj(:,3);
            assert(all(sum(shared,2)==2),'oBEM:BoundaryOperator:pairs', ...
                   'Every pair in ed2el must share exactly two nodes.');
            [~,perm] = sort(~shared,2);             % stable: shared nodes first
            Ri = Ri(sub2ind([Np 3],repmat((1:Np)',1,3),perm));
            Rj = [Ri(:,1:2), sum(Rj,2)-Ri(:,1)-Ri(:,2)];

            [w,l] = oBEM.tools.tensorQuad(4,order);
            xi = l(:,1); e1 = l(:,2); e2 = l(:,3); e3 = l(:,4);

            % (x1,x2,y1,y2), shared edge x2 = y2 = 0
            P = [xi,                xi.*e1.*e3,         xi.*(1-e1.*e2),     xi.*e1.*(1-e2)
                 xi,                xi.*e1,             xi.*(1-e1.*e2.*e3), xi.*e1.*e2.*(1-e3)
                 xi.*(1-e1.*e2),     xi.*e1.*(1-e2),     xi,                 xi.*e1.*e2.*e3
                 xi.*(1-e1.*e2.*e3), xi.*e1.*e2.*(1-e3), xi,                 xi.*e1
                 xi.*(1-e1.*e2.*e3), xi.*e1.*(1-e2.*e3), xi,                 xi.*e1.*e2];
            W = [w.*xi.^3.*e1.^2; repmat(w.*xi.^3.*e1.^2.*e2,4,1)];

            [A,At] = obj.pairIntegral(pairs(:,1),pairs(:,2),Ri,Rj,P,W);
            Ei = obj.dofs(pairs(:,1),:);
            Ej = obj.dofs(pairs(:,2),:);
        end

        function [A,Ei,Ej,At] = sameVertex(obj, order)
        %SAMEVERTEX blocks for pairs sharing one node (2 Sauter-Schwab maps)
        %   Rows of A(:,:,p) belong to the DOFs Ei(p,:), columns to Ej(p,:).
        %   At: the same pairs with k(y,x), see pairIntegral.
            if nargin < 2, order = obj.order.vertex; end
            pairs = obj.mesh.node2el;
            Ri = obj.mesh.el(pairs(:,1),:);
            Rj = obj.mesh.el(pairs(:,2),:);

            % reorder: shared node first in both
            shared = Ri==Rj(:,1) | Ri==Rj(:,2) | Ri==Rj(:,3);
            assert(all(sum(shared,2)==1),'oBEM:BoundaryOperator:pairs', ...
                   'Every pair in node2el must share exactly one node.');
            [~,ki] = max(shared,[],2);
            s = Ri(sub2ind(size(Ri),(1:size(Ri,1))',ki));
            [~,kj] = max(Rj==s,[],2);
            Ri = obj.rotateFirst(Ri,ki);
            Rj = obj.rotateFirst(Rj,kj);

            [w,l] = oBEM.tools.tensorQuad(4,order);
            xi = l(:,1); e1 = l(:,2); e2 = l(:,3); e3 = l(:,4);

            % (x1,x2,y1,y2), shared vertex x = y = (0,0)
            P = [xi,     xi.*e1,     xi.*e2, xi.*e2.*e3
                 xi.*e2, xi.*e2.*e3, xi,     xi.*e1];
            W = repmat(w.*xi.^3.*e2,2,1);

            [A,At] = obj.pairIntegral(pairs(:,1),pairs(:,2),Ri,Rj,P,W);
            Ei = obj.dofs(pairs(:,1),:);
            Ej = obj.dofs(pairs(:,2),:);
        end

        function [A,Ei,Ej,At] = disjoint(obj, order)
        %DISJOINT blocks for pairs without common nodes
        %   Smooth integrand: product of a triangle rule exact up to
        %   polynomial degree order on each triangle, see simplexRule.
        %   Rows of A(:,:,p) belong to the DOFs Ei(p,:), columns to Ej(p,:).
        %   At: the same pairs with k(y,x), see pairIntegral.
            if nargin < 2, order = obj.order.disjoint; end
            pairs = obj.mesh.disj;

            [X,w] = obj.simplexRule(order);
            [a,b] = ndgrid(1:numel(w));
            % points on T = {0<=x2<=x1<=1}: x1 = u+v, x2 = v
            P = [sum(X(a(:),:),2), X(a(:),2), sum(X(b(:),:),2), X(b(:),2)];
            W = w(a(:)).*w(b(:));

            [A,At] = obj.pairIntegral(pairs(:,1),pairs(:,2), ...
                    obj.mesh.el(pairs(:,1),:),obj.mesh.el(pairs(:,2),:),P,W);
            Ei = obj.dofs(pairs(:,1),:);
            Ej = obj.dofs(pairs(:,2),:);
        end

        function [A,At] = pairIntegral(obj, ti, tj, Ri, Rj, P, W)
        %PAIRINTEGRAL integrates the kernel for pairs of triangles
        %   A(a,b,p)  = int_Ti int_Tj f_a(x) . k(x,y) f_b(y) ds_y ds_x
        %   At(a,b,p) = int_Ti int_Tj f_a(x) . k(y,x) f_b(y) ds_y ds_x
        %               (= A for symmetric kernels); pagetranspose(At) is
        %               the block of the pair (tj,ti)
        %   ti, tj  element ids of the pairs
        %   Ri, Rj  their node lists, reordered as the transformation needs
        %   P       Nq x 4 points (x1,x2,y1,y2) on T = {0<=x2<=x1<=1}; node
        %           k of Ri/Rj sits at vertex k of T
        %   The points are mapped back to the original node order mesh.el,
        %   where the basis functions, the (possibly curved) geometry and
        %   the Piola frames are evaluated, so A refers to the DOFs
        %   dofs(ti,:) and dofs(tj,:). The back mapping permutes
        %   barycentric coordinates and keeps the area, so the weights W
        %   stay valid. With the frames F (see frame), f J = F*f_ref and
        %       A(a,b) = sum_q W k sum_cd (Fx(:,c).Fy(:,d)) fa_c(X) fb_d(Y).

            % map T to the reference triangle: u = x1-x2, v = x2
            X = [P(:,1)-P(:,2), P(:,2)];
            Y = [P(:,3)-P(:,4), P(:,4)];
            Nq = numel(W);
            nb = obj.fe.DOFsPerElement;
            twoWay = ~obj.symmetric && nargout > 1;

            PS = perms(1:3);
            [~,ki] = ismember(obj.permOf(obj.mesh.el(ti,:),Ri),PS,'rows');
            [~,kj] = ismember(obj.permOf(obj.mesh.el(tj,:),Rj),PS,'rows');

            A = zeros(nb*nb,numel(ti));
            if twoWay
                At = A;
            end
            [grp,~,g] = unique([ki kj],'rows');
            chunk = max(1,floor(2e7/(3*Nq)));
            for k = 1:size(grp,1)
                Xo = obj.toOriginal(X,PS(grp(k,1),:));
                Yo = obj.toOriginal(Y,PS(grp(k,2),:));

                % Kc{c,d}(q,a+nb*(b-1)) = fa_c(X_q)*fb_d(Y_q)
                Bx = obj.refBasis(Xo);                              % Nq x nb x nc
                By = obj.refBasis(Yo);
                nc = size(Bx,3);
                Kc = cell(nc);
                for c = 1:nc
                    for d = 1:nc
                        Kc{c,d} = reshape(Bx(:,:,c).*reshape(By(:,:,d),Nq,1,nb),Nq,nb*nb)';
                    end
                end
                idx = find(g==k);

                % frames and normals once per element of the group; the
                % points are cheaper to recompute per pair
                [ui,~,ii] = unique(ti(idx));
                [uj,~,jj] = unique(tj(idx));
                [Fe,~,~,ne] = obj.frame(ui,Xo);                    % m x nc x Nq x nu
                [Ff,~,~,nf] = obj.frame(uj,Yo);
                [~,Nx] = oBEM.tools.lagrangeTriangle(obj.mesh.geoOrder,Xo);
                [~,Ny] = oBEM.tools.lagrangeTriangle(obj.mesh.geoOrder,Yo);

                for s = 1:chunk:numel(idx)
                    c = s:min(s+chunk-1,numel(idx));
                    x = pagemtimes(obj.nodes(:,:,ti(idx(c))),Nx');  % 3 x Nq x nc
                    y = pagemtimes(obj.nodes(:,:,tj(idx(c))),Ny');
                    if obj.needsNormals
                        [G1,G2] = obj.kernel(x-y,ne(:,:,ii(c)),nf(:,:,jj(c)));
                    else
                        [G1,G2] = obj.kernel(x-y,[],[]);
                    end
                    for a = 1:nc
                        for b = 1:nc
                            M = reshape(sum(Fe(:,a,:,ii(c)).*Ff(:,b,:,jj(c)),1),Nq,[]);
                            A(:,idx(c)) = A(:,idx(c)) + Kc{a,b}*(W.*G1.*M);
                            if twoWay
                                At(:,idx(c)) = At(:,idx(c)) + Kc{a,b}*(W.*G2.*M);
                            end
                        end
                    end
                end
            end
            A = reshape(A,nb,nb,[]);
            if twoWay
                At = reshape(At,nb,nb,[]);
            else
                At = A;
            end
        end

        function [x,J,N] = geometry(obj, t, X)
        %GEOMETRY points x (3 x Nq x nt), surface element J (Nq x nt,
        %|dx/du x dx/dv|) and outer normal times surface element N
        %(3 x Nq x nt) of the elements t at the reference points X (Nq x 2),
        %for flat and curved elements
            [~,Nl,dN] = oBEM.tools.lagrangeTriangle(obj.mesh.geoOrder,X);
            C = obj.nodes(:,:,t);
            x = pagemtimes(C,Nl');
            N = cross(pagemtimes(C,dN(:,:,1)'),pagemtimes(C,dN(:,:,2)'),1);
            J = reshape(vecnorm(N),size(X,1),[]);
            if nargout > 2
                N = N.*reshape(obj.mesh.elOrient(t),1,1,[]);
            end
        end

        function [F,J,x,n] = frame(obj, t, X)
        %FRAME Piola frames of the elements t at the reference points
        %X (Nq x 2): F (m x nc x Nq x nt) with f*J = F*f_ref for the
        %quantity f of the basis (see field), J (Nq x nt) the surface
        %element, x (3 x Nq x nt) the points and n (3 x Nq x nt) the unit
        %outer normals.
        %   H1 value          m = 1, nc = 1: F = J
        %   HDiv value        m = 3, nc = 2: F = o*Dk
        %   HCurl value       m = 3, nc = 2: F = J*Dk*inv(Dk'*Dk)
        %   HDiv div, HCurl curl  m = 1, nc = 1: F = o
            [~,Nl,dN] = oBEM.tools.lagrangeTriangle(obj.mesh.geoOrder,X);
            C = obj.nodes(:,:,t);
            Nq = size(X,1);
            nt = numel(t);
            x = pagemtimes(C,Nl');
            xu = pagemtimes(C,dN(:,:,1)');
            xv = pagemtimes(C,dN(:,:,2)');
            cr = cross(xu,xv,1);
            Jr = vecnorm(cr);                                       % 1 x Nq x nt
            o = reshape(obj.mesh.elOrient(t),1,1,[]);
            J = reshape(Jr,Nq,nt);
            n = cr.*o./Jr;

            switch [obj.space '_' obj.field]
                case 'H1_value'
                    F = reshape(Jr,1,1,Nq,nt);
                case 'HDiv_value'
                    F = cat(2,reshape(xu.*o,3,1,Nq,nt),reshape(xv.*o,3,1,Nq,nt));
                case 'HCurl_value'
                    % J*Dk*inv(G) = Dk*adj(G)/J with the metric G = Dk'*Dk
                    G11 = sum(xu.*xu,1);
                    G12 = sum(xu.*xv,1);
                    G22 = sum(xv.*xv,1);
                    F = cat(2,reshape((xu.*G22-xv.*G12)./Jr,3,1,Nq,nt), ...
                              reshape((xv.*G11-xu.*G12)./Jr,3,1,Nq,nt));
                otherwise                                           % div, curl
                    F = repmat(reshape(o,1,1,1,nt),1,1,Nq,1);
            end
        end

        function B = refBasis(obj, X)
        %REFBASIS reference quantities of the basis at the points X:
        %B (Nq x DOFsPerElement x nc), nc = 2 components of vector fields,
        %nc = 1 for H1 functions, divergences and curls
            Nq = size(X,1);
            nb = obj.fe.DOFsPerElement;
            switch [obj.space '_' obj.field]
                case 'H1_value'
                    f = obj.fe.phi{1};
                    nc = 1;
                case {'HDiv_value','HCurl_value'}
                    f = obj.fe.N{1};
                    nc = 2;
                case 'HDiv_div'
                    f = obj.fe.divN{1};
                    nc = 1;
                case 'HCurl_curl'
                    f = obj.fe.curlN{1};
                    nc = 1;
            end
            B = zeros(Nq,nb,nc);
            for q = 1:Nq
                B(q,:,:) = reshape(f(X(q,1),X(q,2))',1,nb,nc);
            end
        end

        function Phi = basis(obj, X)
        %BASIS reference basis at the points X: Nq x DOFsPerElement for
        %scalar quantities, Nq x DOFsPerElement x 2 for vector fields
            Phi = obj.refBasis(X);
        end

        function b = loadVector(obj, g, order)
        %LOADVECTOR b(i) = int_G g(x) . f_i(x) ds_x
        %   g is either a function handle taking an N x 3 matrix of points
        %   and returning N x m values, or an Nint x m matrix of constant
        %   values per element (e.g. potentials of parts); m = 3 for vector
        %   fields, m = 1 otherwise. order: Gauss order of the triangle
        %   rule (default 4+p).
            if nargin < 3, order = 4+max(obj.fe.degree,1); end
            [X,W] = obj.triangleRule(order);
            [F,~,x] = obj.frame(1:obj.mesh.Nint,X);
            B = obj.refBasis(X);
            [m,nc,~,nt] = size(F);

            b = zeros(nt,obj.fe.DOFsPerElement);
            for q = 1:numel(W)
                if isnumeric(g)
                    gq = g;
                else
                    gq = g(permute(x(:,q,:),[3 1 2]));              % Nint x 3
                end
                % g.F(:,c) for every element: nt x nc
                gF = reshape(sum(reshape(gq.',m,1,nt).*reshape(F(:,:,q,:),m,nc,nt),1),nc,nt).';
                b = b + W(q)*gF*reshape(B(q,:,:),[],nc)';
            end
            b = accumarray(obj.dofs(:),b(:),[obj.Ndof 1]);
        end

        function M = mass(obj, order)
        %MASS sparse Gram matrix M(i,j) = int_G f_i(x) . f_j(x) ds_x,
        %e.g. for the identity part of second kind operators or L2
        %projections. order: Gauss order of the triangle rule
        %(default 4+p).
            if nargin < 2, order = 4+max(obj.fe.degree,1); end
            [X,W] = obj.triangleRule(order);
            [F,J] = obj.frame(1:obj.mesh.Nint,X);
            B = obj.refBasis(X);
            [Nq,nb,nc] = size(B);

            Me = zeros(nb*nb,obj.mesh.Nint);
            for c = 1:nc
                for d = 1:nc
                    K = reshape(B(:,:,c).*reshape(B(:,:,d),Nq,1,nb),Nq,nb*nb);
                    G = reshape(sum(F(:,c,:,:).*F(:,d,:,:),1),Nq,[])./J;
                    Me = Me + K'*(W.*G);
                end
            end
            [a,b] = ndgrid(1:nb);
            I = obj.dofs(:,a(:))';
            Jd = obj.dofs(:,b(:))';
            M = sparse(I(:),Jd(:),Me(:),obj.Ndof,obj.Ndof);
        end

        function fJ = densityTimesJ(obj, sigma, X)
        %DENSITYTIMESJ quantity f of the discrete function sigma (Ndof x 1)
        %times the surface element at the reference points X (Nq x 2):
        %m x Nq x Nint (m = 3 for vector fields, 1 otherwise)
            F = obj.frame(1:obj.mesh.Nint,X);
            B = obj.refBasis(X);                                    % Nq x nb x nc
            s = sigma(obj.dofs);                                    % Nint x nb
            [m,nc,Nq,nt] = size(F);
            fJ = zeros(m,Nq,nt);
            for c = 1:nc
                fr = (s*B(:,:,c)').';                               % Nq x Nint
                fJ = fJ + reshape(F(:,c,:,:),m,Nq,nt).*reshape(fr,1,Nq,nt);
            end
        end

        function f = evaluate(obj, sigma, X)
        %EVALUATE quantity f (see field) of the discrete function sigma
        %(Ndof x 1) at the reference points X (Nq x 2) of every element:
        %Nint x Nq, or Nint x Nq x 3 for vector fields
            [~,J] = obj.frame(1:obj.mesh.Nint,X);
            fJ = obj.densityTimesJ(sigma,X);
            f = permute(fJ./reshape(J,1,size(J,1),[]),[3 2 1]);
        end
    end

    methods (Static)
        function [X,W] = triangleRule(order)
        %TRIANGLERULE Duffy-collapsed Gauss rule on the reference triangle
        %(0,0),(1,0),(0,1). X is Nq x 2, the weights W sum to 1/2.
            [w,l] = oBEM.tools.tensorQuad(2,order);
            X = [l(:,1).*(1-l(:,2)), l(:,1).*l(:,2)];
            W = w.*l(:,1);
        end

        function [X,W] = simplexRule(degree)
        %SIMPLEXRULE rule on the reference triangle (0,0),(1,0),(0,1) exact
        %for polynomials up to the given degree: the symmetric rules of
        %oBEM.tools.gaussSimplex up to degree 7 (fewer points), above that
        %the Duffy-collapsed Gauss rule, which is exact up to degree 2n-2
        %with n points per direction. X is Nq x 2, W sums to 1/2.
            if degree <= 7
                [W,l] = oBEM.tools.gaussSimplex(2,max(degree,1));
                W = W(:);
                X = reshape(l,2,[])';
            else
                [X,W] = oBEM.BoundaryOperator.triangleRule(ceil(degree/2)+1);
            end
        end
    end

    methods (Static, Access = protected)
        function Xo = toOriginal(X, perm)
        % reference points X given for the reordered nodes E(perm) mapped
        % to the original node order E: lambda(perm) = lambda'
            lam = zeros(size(X,1),3);
            lam(:,perm) = [1-X(:,1)-X(:,2), X(:,1), X(:,2)];
            Xo = lam(:,2:3);
        end

        function V = addBlocks(V, A, Ei, Ej)
        % scatter-add A(:,:,p) at rows Ei(p,:), columns Ej(p,:)
            nb = size(A,1);
            [a,b] = ndgrid(1:nb);
            I = Ei(:,a(:))';
            J = Ej(:,b(:))';
            V = V + accumarray([I(:) J(:)],A(:),size(V));
        end

        function E = rotateFirst(E, k)
        % cyclically rotate each row so that column k becomes column 1
            idx = mod([k, k+1, k+2]-1,3)+1;
            E = E(sub2ind(size(E),repmat((1:size(E,1))',1,3),idx));
        end

        function perm = permOf(E, R)
        % perm(p,:) such that R(p,:) = E(p,perm(p,:))
            perm = zeros(size(R));
            for k = 1:3
                [~,perm(:,k)] = max(E==R(:,k),[],2);
            end
        end
    end
end
