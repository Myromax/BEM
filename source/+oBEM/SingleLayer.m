classdef SingleLayer < handle
    %SINGLELAYER Galerkin matrix of the Laplace single layer potential
    %   V(i,j) = int_G int_G phi_i(x) phi_j(y) / (4*pi*|x-y|) ds_y ds_x
    %   for H1 elements of any order on a closed triangulated surface in 3D.
    %
    %   Pairs of elements are integrated depending on how they touch:
    %   identical, common edge, common vertex: Sauter-Schwab transformations
    %   disjoint: Duffy-collapsed tensor Gauss rule
    %
    %   Degrees of freedom: nodes 1..Nco, then (p-1) per edge, then the
    %   interior functions of every element, see dofs.
    %
    %   Example:
    %       mesh = oBEM.Geometry;
    %       mesh.load_surface_msh('Ball.msh');
    %       mesh.create_adjacency;
    %       fe = oBEM.elements.loadFE('H1_2D_Order_2');
    %       sl = oBEM.SingleLayer(mesh,fe);
    %       V  = sl.assemble;

    properties
        % oBEM.Geometry of a closed surface, create_adjacency must have run
        mesh;

        % oBEM.elements.H1Element on the reference triangle (0,0),(1,0),(0,1)
        fe;

        % Gauss order per direction of the 4D rules for each pair type,
        % set from the element degree p in the constructor
        order;

        % (Nint, DOFsPerElement) local to global DOF map
        dofs;

        % number of global DOFs
        Ndof;

        % assembled Ndof x Ndof single layer matrix
        V;
    end

    methods
        function obj = SingleLayer(mesh, fe)
            obj.mesh = mesh;
            obj.fe = fe;
            if isempty(mesh.ed2el)
                mesh.create_adjacency;
            end
            p = fe.degree;
            obj.order = struct('same',4+p,'edge',4+p,'vertex',4+p,'disjoint',3+p);
            obj.createDOFs;
        end

        function createDOFs(obj)
        %CREATEDOFS local to global DOF map in the order of fe.phi:
        %   3 node functions, (p-1) functions per edge (degree outer, local
        %   edge 1-2, 1-3, 2-3 inner), then the interior functions
            m = obj.mesh;
            nE = obj.fe.degree-1;
            nI = obj.fe.DOFsPerElement-3-3*nE;

            D = m.el;
            for i = 0:nE-1
                D = [D, m.Nco + (m.el2ed-1)*nE + i+1]; %#ok<AGROW>
            end
            if nI > 0
                D = [D, m.Nco + m.Ned*nE + (0:m.Nint-1)'*nI + (1:nI)];
            end
            obj.dofs = D;
            obj.Ndof = m.Nco + m.Ned*nE + m.Nint*nI;
        end

        function V = assemble(obj)
        %ASSEMBLE assembles V from all four pair types
            V = zeros(obj.Ndof);

            [A,Ei,Ej] = obj.sameElement;
            V = obj.addBlocks(V,A,Ei,Ej);

            % each unordered pair appears once: add (i,j) and (j,i)
            for f = {@obj.sameEdge, @obj.sameVertex, @obj.disjoint}
                [A,Ei,Ej] = f{1}();
                V = obj.addBlocks(V,A,Ei,Ej);
                V = obj.addBlocks(V,pagetranspose(A),Ej,Ei);
            end
            obj.V = V;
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

        function [A,Ei,Ej] = sameEdge(obj, order)
        %SAMEEDGE blocks for pairs sharing one edge (5 Sauter-Schwab maps)
        %   Rows of A(:,:,p) belong to the DOFs Ei(p,:), columns to Ej(p,:).
            if nargin < 2, order = obj.order.edge; end
            pairs = obj.mesh.ed2el;
            Np = size(pairs,1);
            Ri = obj.mesh.el(pairs(:,1),:);
            Rj = obj.mesh.el(pairs(:,2),:);

            % reorder: Ri = [p q r], Rj = [p q s] with (p,q) the shared edge
            shared = Ri==Rj(:,1) | Ri==Rj(:,2) | Ri==Rj(:,3);
            assert(all(sum(shared,2)==2),'oBEM:SingleLayer:pairs', ...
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

            A = obj.pairIntegral(pairs(:,1),pairs(:,2),Ri,Rj,P,W);
            Ei = obj.dofs(pairs(:,1),:);
            Ej = obj.dofs(pairs(:,2),:);
        end

        function [A,Ei,Ej] = sameVertex(obj, order)
        %SAMEVERTEX blocks for pairs sharing one node (2 Sauter-Schwab maps)
        %   Rows of A(:,:,p) belong to the DOFs Ei(p,:), columns to Ej(p,:).
            if nargin < 2, order = obj.order.vertex; end
            pairs = obj.mesh.node2el;
            Ri = obj.mesh.el(pairs(:,1),:);
            Rj = obj.mesh.el(pairs(:,2),:);

            % reorder: shared node first in both
            shared = Ri==Rj(:,1) | Ri==Rj(:,2) | Ri==Rj(:,3);
            assert(all(sum(shared,2)==1),'oBEM:SingleLayer:pairs', ...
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

            A = obj.pairIntegral(pairs(:,1),pairs(:,2),Ri,Rj,P,W);
            Ei = obj.dofs(pairs(:,1),:);
            Ej = obj.dofs(pairs(:,2),:);
        end

        function [A,Ei,Ej] = disjoint(obj, order)
        %DISJOINT blocks for pairs without common nodes
        %   Smooth integrand: Duffy-collapsed Gauss rule x = (a, a*b) on
        %   each triangle. Rows of A(:,:,p) belong to the DOFs Ei(p,:),
        %   columns to Ej(p,:).
            if nargin < 2, order = obj.order.disjoint; end
            pairs = obj.mesh.disj;

            [w,l] = oBEM.tools.tensorQuad(4,order);
            P = [l(:,1), l(:,1).*l(:,2), l(:,3), l(:,3).*l(:,4)];
            W = w.*l(:,1).*l(:,3);

            A = obj.pairIntegral(pairs(:,1),pairs(:,2), ...
                    obj.mesh.el(pairs(:,1),:),obj.mesh.el(pairs(:,2),:),P,W);
            Ei = obj.dofs(pairs(:,1),:);
            Ej = obj.dofs(pairs(:,2),:);
        end

        function A = pairIntegral(obj, ti, tj, Ri, Rj, P, W)
        %PAIRINTEGRAL integrates the kernel for pairs of triangles
        %   A(:,:,p) = sum_q W(q) phi(x_q)'*phi(y_q) / (4*pi*|x_q-y_q|)
        %              * |detD_i| * |detD_j|
        %   ti, tj  element ids of the pairs
        %   Ri, Rj  their node lists, reordered as the transformation needs
        %   P       Nq x 4 points (x1,x2,y1,y2) on T = {0<=x2<=x1<=1}; node
        %           k of Ri/Rj sits at vertex k of T
        %   The basis functions are evaluated in the original node order
        %   mesh.el, so A refers to the DOFs dofs(ti,:) and dofs(tj,:).

            % map T to the reference triangle: u = x1-x2, v = x2
            X = [P(:,1)-P(:,2), P(:,2)];
            Y = [P(:,3)-P(:,4), P(:,4)];
            Nq = numel(W);
            nb = obj.fe.DOFsPerElement;

            % basis values for all 6 node permutations, grouped by pair type
            PS = perms(1:3);
            [~,ki] = ismember(obj.permOf(obj.mesh.el(ti,:),Ri),PS,'rows');
            [~,kj] = ismember(obj.permOf(obj.mesh.el(tj,:),Rj),PS,'rows');
            PhiX = obj.basisPermuted(X,PS);
            PhiY = obj.basisPermuted(Y,PS);

            [ci,Di,di] = obj.triGeometry(Ri);
            [cj,Dj,dj] = obj.triGeometry(Rj);

            A = zeros(nb*nb,numel(ti));
            [grp,~,g] = unique([ki kj],'rows');
            chunk = max(1,floor(2e7/(3*Nq)));
            for k = 1:size(grp,1)
                % K(q,a+nb*(b-1)) = phi_a(x_q)*phi_b(y_q)
                K = reshape(PhiX(:,:,grp(k,1)).*reshape(PhiY(:,:,grp(k,2)),Nq,1,nb),Nq,nb*nb);
                idx = find(g==k);
                for s = 1:chunk:numel(idx)
                    c = idx(s:min(s+chunk-1,end));
                    x = ci(:,:,c) + pagemtimes(Di(:,:,c),X');      % 3 x Nq x nc
                    y = cj(:,:,c) + pagemtimes(Dj(:,:,c),Y');
                    G = reshape(1./(4*pi*vecnorm(x-y)),Nq,[]);
                    A(:,c) = K'*(W.*G);
                end
            end
            A = reshape(A,nb,nb,[]).*di.*dj;
        end

        function [c,D,detD] = triGeometry(obj, E)
        %TRIGEOMETRY origin c, Jacobian D (3x2) and |det| = 2*area for the
        %triangles with node lists E (Np x 3)
            co = double(obj.mesh.co);
            c = co(:,:,E(:,1));
            D = [co(:,:,E(:,2))-c, co(:,:,E(:,3))-c];
            detD = vecnorm(cross(D(:,1,:),D(:,2,:)));
        end

        function b = loadVector(obj, g, order)
        %LOADVECTOR b(i) = int_G g(x) phi_i(x) ds_x
        %   g is a function handle taking an N x 3 matrix of points and
        %   returning N x 1 values. order: Gauss order of the triangle rule
        %   (default 4+p).
            if nargin < 3, order = 4+obj.fe.degree; end
            [X,W] = obj.triangleRule(order);
            [c,D,detD] = obj.triGeometry(obj.mesh.el);

            b = zeros(obj.mesh.Nint,obj.fe.DOFsPerElement);
            for q = 1:numel(W)
                x = permute(c + pagemtimes(D,X(q,:)'),[3 1 2]);     % Nint x 3
                b = b + W(q)*g(x).*obj.fe.phi{1}(X(q,1),X(q,2));
            end
            b = accumarray(obj.dofs(:),reshape(b.*detD(:),[],1),[obj.Ndof 1]);
        end

        function u = potential(obj, sigma, x, order)
        %POTENTIAL single layer potential of the density sigma (Ndof x 1)
        %   u(x) = int_G sigma(y) / (4*pi*|x-y|) ds_y
        %   for points x (N x 3) away from G. order: Gauss order of the
        %   triangle rule (default 4+p).
            if nargin < 4, order = 4+obj.fe.degree; end
            [X,W] = obj.triangleRule(order);
            [c,D,detD] = obj.triGeometry(obj.mesh.el);
            s = sigma(obj.dofs);                                    % Nint x nb

            u = zeros(size(x,1),1);
            for q = 1:numel(W)
                y = permute(c + pagemtimes(D,X(q,:)'),[3 1 2]);     % Nint x 3
                sy = (s*obj.fe.phi{1}(X(q,1),X(q,2))').*detD(:);
                r = vecnorm(permute(x,[1 3 2]) - permute(y,[3 1 2]),2,3);
                u = u + W(q)*(1./(4*pi*r))*sy;
            end
        end

        function f = evaluate(obj, sigma, X)
        %EVALUATE values of the discrete function sigma (Ndof x 1) at the
        %reference points X (Nq x 2) of every element: f is Nint x Nq
            s = sigma(obj.dofs);
            f = zeros(obj.mesh.Nint,size(X,1));
            for q = 1:size(X,1)
                f(:,q) = s*obj.fe.phi{1}(X(q,1),X(q,2))';
            end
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
    end

    methods (Access = private)
        function Phi = basisPermuted(obj, X, PS)
        %BASISPERMUTED Phi(q,:,k): basis functions at the point X(q,:) given
        %in the reordered node order E(PS(k,:)), evaluated in the original
        %node order E. Barycentric coordinates: lambda(PS(k,:)) = lambda'.
            Nq = size(X,1);
            Phi = zeros(Nq,obj.fe.DOFsPerElement,size(PS,1));
            for k = 1:size(PS,1)
                for q = 1:Nq
                    lam = zeros(1,3);
                    lam(PS(k,:)) = [1-X(q,1)-X(q,2), X(q,1), X(q,2)];
                    Phi(q,:,k) = obj.fe.phi{1}(lam(2),lam(3));
                end
            end
        end
    end

    methods (Static, Access = private)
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
