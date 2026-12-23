function ef = cont2D4uf_s(ec,t, stress)
q = 1/sqrt(3);

gpcoord = [-q -q;
    q -q;
    q  q;
    -q  q];

ef = zeros(8,1);

for gp = 1:3
    xi = gpcoord(gp, 1);
    eta = gpcoord(gp, 2);

    [~, B, J] = H_B_J(ec, xi, eta);

    sigma = stress{gp};

    ef = ef + B'*sigma*det(J)*t;
end
end