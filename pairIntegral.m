function A = pairIntegral(co, Ei, Ej, fe, X, Y, W)
%PAIRINTEGRAL Single-layer Galerkin blocks for pairs of triangles
%   A(:,:,p) = sum_q W(q) * phi(X(q,:))' * phi(Y(q,:)) / (4*pi*|x_q - y_q|)
%              * |detD_i| * |detD_j|
%
%   co      3x1xNco node coordinates
%   Ei, Ej  Np x 3 node indices of the two triangles of each pair. Local
%           node k of Ei/Ej is mapped to vertex k of the ofem reference
%           triangle (0,0),(1,0),(0,1).
%   fe      ofem_v2 H1 element (fe.phi{1}(u,v) returns 1x3)
%   X, Y    Nq x 2 quadrature points on the reference triangle
%   W       Nq x 1 weights (including all transformation Jacobians)
%
%   Rows of A(:,:,p) belong to the nodes Ei(p,:), columns to Ej(p,:).

    [ci, Di, di] = triGeometry(co, Ei);
    [cj, Dj, dj] = triGeometry(co, Ej);

    A = zeros(3,3,size(Ei,1));
    for q = 1:numel(W)
        phii = fe.phi{1}(X(q,1),X(q,2));
        phij = fe.phi{1}(Y(q,1),Y(q,2));
        d = (ci + pagemtimes(Di,X(q,:)')) - (cj + pagemtimes(Dj,Y(q,:)'));
        A = A + W(q)*(phii'*phij)./(4*pi*vecnorm(d));
    end
    A = A.*di.*dj;
end

function [c, D, detD] = triGeometry(co, E)
    c = co(:,:,E(:,1));
    D = [co(:,:,E(:,2))-c, co(:,:,E(:,3))-c];
    detD = vecnorm(cross(D(:,1,:),D(:,2,:)));   % = 2*area
end
