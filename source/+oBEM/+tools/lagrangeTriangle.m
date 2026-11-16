function [B, N, dN] = lagrangeTriangle(g, X)
%LAGRANGETRIANGLE Lagrange shape functions of order g on the reference
%triangle (0,0),(1,0),(0,1) in gmsh node ordering (msh types 2, 9, 21)
%
%   B = lagrangeTriangle(g)            reference node coordinates (nN x 2)
%   [B, N, dN] = lagrangeTriangle(g,X) also the shape functions N (Nq x nN)
%                                      and their derivatives dN (Nq x nN x 2,
%                                      d/du and d/dv) at the points X (Nq x 2)
%
%   Node ordering: the 3 vertices, then the edge nodes of edge 1-2, 2-3,
%   3-1 (each from its first to its second vertex), then interior nodes.

    switch g
        case 1
            B = [0 0; 1 0; 0 1];
        case 2
            B = [0 0; 1 0; 0 1; 1/2 0; 1/2 1/2; 0 1/2];
        case 3
            B = [0 0; 1 0; 0 1; 1/3 0; 2/3 0; 2/3 1/3; 1/3 2/3; 0 2/3; 0 1/3; 1/3 1/3];
        otherwise
            error('oBEM:tools:lagrangeTriangle','Geometry order %d not supported.',g);
    end
    if nargin < 2
        return
    end

    % monomials u^a v^b with a+b <= g
    [a,b] = deal([]);
    for d = 0:g
        a = [a, d-(0:d)]; %#ok<AGROW>
        b = [b, 0:d];     %#ok<AGROW>
    end

    % N = mono(X)/M with M the Vandermonde matrix of the nodes
    M = B(:,1).^a .* B(:,2).^b;
    u = X(:,1);
    v = X(:,2);
    N = (u.^a .* v.^b)/M;
    dN = cat(3, (a.*u.^max(a-1,0) .* v.^b)/M, ...
                (u.^a .* b.*v.^max(b-1,0))/M);
end
