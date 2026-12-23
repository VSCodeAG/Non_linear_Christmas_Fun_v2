function [H, B, J] = H_B_J(ec, xi, eta)


%Derivator av formfunktion
Giso = 1/4*[-(1-eta) 1-eta  1+eta -(1+eta);
    -(1-xi) -(1+xi)  1+xi   1-xi];

J = ec * Giso';

G = J'\Giso;

b = G(1,:); c = G(2,:);

b1 = b(1); b2 = b(2); b3 = b(3); b4 = b(4);
c1 = c(1); c2 = c(2); c3 = c(3); c4 = c(4);

H = [b1  0  b2  0  b3  0  b4 0;
     c1  0  c2  0  c3  0  c4 0;
     0   b1 0   b2 0   b3 0  b4;
     0   c1 0   c2 0   c3 0  c4];

%g = H*ed(:);

%F = [1; 0; 0; 1] + g;

%B samma i linjär FEM som han sa på förel.
B = [ b1 0  b2 0  b3 0  b4 0;
      0  c1 0  c2 0  c3 0  c4;
      c1 b1 c2 b2 c3 b3 c4 b4];
end