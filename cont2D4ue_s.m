function Ke = cont2D4ue_s(ec, t, D, stress)
Ke = zeros(8,8);

q = 1/sqrt(3);

gpcoord = [-q -q;
    q -q;
    q  q;
    -q  q];

for gp = 1:4

    xi = gpcoord(gp, 1);
    eta = gpcoord(gp, 2);

    [H, B, J] = H_B_J(ec, xi, eta);

    sigma = stress{gp};

    sigma11 = sigma(1);
    sigma22 = sigma(2);
    sigma12 = sigma(3);

    R = [sigma11 sigma12    0      0;
        sigma12 sigma22     0      0;
        0       0       sigma11 sigma12;
        0       0       sigma12 sigma22];

    Dgp = D{gp};

    Kmat = B'*Dgp*B;
    Kgeo = H'*R*H;

    Ke = Ke + (Kmat + Kgeo)*det(J)*t;

end
end