% might split this up into two quadrules one line one cube
[w,l] = tensorQuad(4,2);

% random order xi, eta1, eta2, eta3

m1 = [1 0 0 0
     1 -1 1 0
     1 0 0 -1
     0 -1 0 0];
m2 = [1 0 0 1
     1 -1 0 0
     1 0 0 0
     1 -1 1 0];
m3 = [1 0 0 0
     0 1 -1 -1
     1 0 -1 0
     0 1 1 0];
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
    for i = 1:6
        x = m(:,:,i)*test(q,:)';
        phii = fe.phi{1}(x(1),x(2));
        phij = fe.phi{1}(x(3),x(4));
        dist = vecnorm(c+pagemtimes(Dk,(x(1:2)))-c+pagemtimes(Dk,(x(3:4))));
        G = pageinv(dist)./(4*pi);
        int = int + w(q)*pagemtimes(pagemtimes(pagemtimes(phii,'transpose',phij,'none'),G),detD.^2);
    end
end