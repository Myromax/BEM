function [A, Ei, Ej] = disjointElements(mesh, pairs, fe, order)
%DISJOINTELEMENTS Single-layer blocks for triangle pairs without common nodes
%   [A, Ei, Ej] = disjointElements(mesh, pairs, fe, order)
%
%   pairs  Np x 2 element indices (disj from sortElements)
%   order  Gauss order per direction of the 4D rule (default 4)
%
%   Returns A (3x3xNp) and the node lists Ei, Ej (Np x 3): rows of
%   A(:,:,p) belong to Ei(p,:), columns to Ej(p,:).
%
%   The integrand is smooth, so a Duffy-collapsed tensor Gauss rule on each
%   triangle is used: x = (a, a*b) on T = {0 <= x2 <= x1 <= 1}, weight a.

    if nargin < 4, order = 4; end

    Ei = mesh.el(pairs(:,1),:);
    Ej = mesh.el(pairs(:,2),:);

    [w,l] = tensorQuad(4,order);
    P = [l(:,1), l(:,1).*l(:,2), l(:,3), l(:,3).*l(:,4)];
    W = w.*l(:,1).*l(:,3);

    % map T to the ofem reference triangle: u = x1-x2, v = x2
    X = [P(:,1)-P(:,2), P(:,2)];
    Y = [P(:,3)-P(:,4), P(:,4)];

    A = pairIntegral(mesh.co, Ei, Ej, fe, X, Y, W);
end
