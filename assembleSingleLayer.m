% Assemble the P1-P1 Galerkin single-layer matrix V on the surface mesh,
% using Sauter-Schwab quadrature for identical, edge- and vertex-adjacent
% pairs and plain Gauss quadrature for disjoint pairs.

sortElements                    % mesh, ed2el, node2el, disj, Dk, detD
sameElement                     % int (3x3xNint), fe

[Aed, Eied, Ejed] = sameEdge(mesh, ed2el, fe);
[Avx, Eivx, Ejvx] = sameVertex(mesh, node2el, fe);
[Ads, Eids, Ejds] = disjointElements(mesh, disj, fe);

V = zeros(mesh.Nco);
V = addBlocks(V, int, mesh.el, mesh.el);
% each unordered pair appears once: add (i,j) and (j,i)
V = addBlocks(V, Aed, Eied, Ejed);  V = addBlocks(V, pagetranspose(Aed), Ejed, Eied);
V = addBlocks(V, Avx, Eivx, Ejvx);  V = addBlocks(V, pagetranspose(Avx), Ejvx, Eivx);
V = addBlocks(V, Ads, Eids, Ejds);  V = addBlocks(V, pagetranspose(Ads), Ejds, Eids);

function V = addBlocks(V, A, Ei, Ej)
% scatter-add the local 3x3 blocks A(:,:,p) at rows Ei(p,:), columns Ej(p,:)
    [a,b] = ndgrid(1:3);
    I = Ei(:,a(:))';
    J = Ej(:,b(:))';
    V = V + accumarray([I(:) J(:)], A(:), size(V));
end
