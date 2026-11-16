function [A, Ei, Ej] = sameVertex(mesh, pairs, fe, order)
%SAMEVERTEX Single-layer blocks for triangle pairs sharing exactly one vertex
%   [A, Ei, Ej] = sameVertex(mesh, pairs, fe, order)
%
%   pairs  Np x 2 element indices (node2el from sortElements)
%   order  Gauss order per direction of the 4D rule (default 5)
%
%   Returns A (3x3xNp) and the reordered node lists Ei, Ej (Np x 3): rows of
%   A(:,:,p) belong to Ei(p,:), columns to Ej(p,:). The node order is
%   chosen so that the shared vertex is local node 1 in both triangles.
%
%   Sauter-Schwab common-vertex transformation (2 subregions) on
%   T = {0 <= x2 <= x1 <= 1}, shared vertex x = y = (0,0).

    if nargin < 4, order = 5; end

    Ei = mesh.el(pairs(:,1),:);
    Ej = mesh.el(pairs(:,2),:);

    shared = Ei==Ej(:,1) | Ei==Ej(:,2) | Ei==Ej(:,3);
    assert(all(sum(shared,2)==1), 'sameVertex:pairs', ...
           'Every pair must share exactly one node.');
    [~,ki] = max(shared,[],2);
    s = Ei(sub2ind(size(Ei),(1:size(Ei,1))',ki));
    [~,kj] = max(Ej==s,[],2);
    Ei = rotateFirst(Ei,ki);
    Ej = rotateFirst(Ej,kj);

    [w,l] = tensorQuad(4,order);
    xi = l(:,1); e1 = l(:,2); e2 = l(:,3); e3 = l(:,4);

    % (x1, x2, y1, y2) for the 2 subregions
    P = [xi,     xi.*e1,     xi.*e2, xi.*e2.*e3
         xi.*e2, xi.*e2.*e3, xi,     xi.*e1];
    W = repmat(w.*xi.^3.*e2,2,1);

    % map T to the ofem reference triangle: u = x1-x2, v = x2
    X = [P(:,1)-P(:,2), P(:,2)];
    Y = [P(:,3)-P(:,4), P(:,4)];

    A = pairIntegral(mesh.co, Ei, Ej, fe, X, Y, W);
end

function E = rotateFirst(E, k)
% cyclically rotate each row so that column k becomes column 1
    idx = mod([k, k+1, k+2]-1,3)+1;
    E = E(sub2ind(size(E), repmat((1:size(E,1))',1,3), idx));
end
