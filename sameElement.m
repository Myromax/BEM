% Identical-element (i=j) integrals of the single layer potential via the
% Sauter-Schwab transformation. Run sortElements first (needs mesh, Dk, detD).

if ~exist('Dk','var') || ~exist('detD','var') || ~exist('mesh','var')
    error('sameElement:missingData','Run sortElements first.');
end

% might split this up into two quadrules one line one cube
[w,l] = tensorQuad(4,5);   % order 5: ~4e-4 rel. error vs order 12

% Sauter-Schwab maps for T = {0 <= x2 <= x1 <= 1}:
% (x1,x2,y1,y2) = xi * m_k * [1; eta1; eta1*eta2; eta1*eta2*eta3]

m1 = [1 0 0 0
      1 -1 1 0
      1 0 0 -1
      1 -1 0 0];
m2 = [1 0 0 -1
      1 -1 0 0
      1 0 0 0
      1 -1 1 0];
m3 = [1 0 0 0
      0 1 -1 1
      1 0 -1 0
      0 1 -1 0];
m4 = [1 0 -1 0
      0 1 -1 0
      1 0 0 0
      0 1 -1 1];
m5 = [1 0 0 -1
      0 1 0 -1
      1 0 0 0
      0 1 -1 0];
m6 = [1 0 0 0
      0 1 -1 0
      1 0 0 -1
      0 1 0 -1];
m = zeros(4,4,6);
m(:,:,1) = m1;
m(:,:,2) = m2;
m(:,:,3) = m3;
m(:,:,4) = m4;
m(:,:,5) = m5;
m(:,:,6) = m6;

% attach det J to weights xi^3 eta1^2 eta2

w = w.*l(:,1).^3.*l(:,2).^2.*l(:,3);

% kernel k_2(x,y) = k_1(J(x),J(y),J(y)-J(x))g(x)g(y) =
% b_i(x)k(x,y,y-z)b_j(y) -> g is measure

fe = ofem_v2.elements.loadFE('H1_2D_Order_1');

int = zeros(3,3,mesh.Nint);

for q = 1:size(w,1)
    xi = l(q,1); e1 = l(q,2); e2 = l(q,3); e3 = l(q,4);
    s = xi*[1; e1; e1*e2; e1*e2*e3];
    for i = 1:6
        x = m(:,:,i)*s;
        % map T to the ofem reference triangle (0,0),(1,0),(0,1): u = x1-x2, v = x2
        x = [x(1)-x(2); x(2); x(3)-x(4); x(4)];
        phii = fe.phi{1}(x(1),x(2));
        phij = fe.phi{1}(x(3),x(4));
        dist = vecnorm(pagemtimes(Dk,x(1:2)-x(3:4)));
        G = 1./(4*pi*dist);
        int = int + w(q)*(phii'*phij).*G.*detD.^2;
    end
end
