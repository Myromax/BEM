function [A, Ei, Ej] = sameEdge(mesh, pairs, fe, order)
%SAMEEDGE Single-layer blocks for triangle pairs sharing exactly one edge
%   [A, Ei, Ej] = sameEdge(mesh, pairs, fe, order)
%
%   pairs  Np x 2 element indices (ed2el from sortElements)
%   order  Gauss order per direction of the 4D rule (default 5)
%
%   Returns A (3x3xNp) and the reordered node lists Ei, Ej (Np x 3): rows of
%   A(:,:,p) belong to Ei(p,:), columns to Ej(p,:). The node order is
%   chosen so that the shared edge is local edge 1-2 in both triangles.
%
%   Sauter-Schwab common-edge transformation (5 subregions) on
%   T = {0 <= x2 <= x1 <= 1}, shared edge x2 = y2 = 0.

    if nargin < 4, order = 5; end
    Np = size(pairs,1);

    Ei = mesh.el(pairs(:,1),:);
    Ej = mesh.el(pairs(:,2),:);

    % reorder: Ei = [p q r], Ej = [p q s] with (p,q) the shared edge
    shared = Ei==Ej(:,1) | Ei==Ej(:,2) | Ei==Ej(:,3);
    assert(all(sum(shared,2)==2), 'sameEdge:pairs', ...
           'Every pair must share exactly two nodes.');
    [~,perm] = sort(~shared,2);                     % stable: shared nodes first
    Ei = Ei(sub2ind([Np 3], repmat((1:Np)',1,3), perm));
    Ej = [Ei(:,1:2), sum(Ej,2)-Ei(:,1)-Ei(:,2)];

    [w,l] = tensorQuad(4,order);
    xi = l(:,1); e1 = l(:,2); e2 = l(:,3); e3 = l(:,4);

    % (x1, x2, y1, y2) for the 5 subregions
    P = [xi,                xi.*e1.*e3,         xi.*(1-e1.*e2),     xi.*e1.*(1-e2)
         xi,                xi.*e1,             xi.*(1-e1.*e2.*e3), xi.*e1.*e2.*(1-e3)
         xi.*(1-e1.*e2),     xi.*e1.*(1-e2),     xi,                 xi.*e1.*e2.*e3
         xi.*(1-e1.*e2.*e3), xi.*e1.*e2.*(1-e3), xi,                 xi.*e1
         xi.*(1-e1.*e2.*e3), xi.*e1.*(1-e2.*e3), xi,                 xi.*e1.*e2];
    W = [w.*xi.^3.*e1.^2; repmat(w.*xi.^3.*e1.^2.*e2,4,1)];

    % map T to the ofem reference triangle: u = x1-x2, v = x2
    X = [P(:,1)-P(:,2), P(:,2)];
    Y = [P(:,3)-P(:,4), P(:,4)];

    A = pairIntegral(mesh.co, Ei, Ej, fe, X, Y, W);
end
