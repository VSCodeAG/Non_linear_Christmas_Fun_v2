function defgrad  = cont2D4us_s(ec, edinc, defgrado)
defgrad = cell(4,1);

q = 1/sqrt(3);

gpcoord = [-q -q;
    q -q;
    q  q;
    -q  q];

for gp = 1:4

    xi = gpcoord(gp, 1);
    eta = gpcoord(gp, 2);

    [H, ~, ~] = H_B_J(ec, xi, eta);

    dg = H*edinc(:);

    dF = [1 + dg(1)   dg(2);
        dg(3)   1 + dg(4)];

    defgradogp = defgrado{gp};

    Fold = [defgradogp(1) defgradogp(2);
        defgradogp(3) defgradogp(4)];

    Fnew = dF*Fold; %2x2

    defgrad{gp} = [Fnew(1,1); Fnew(1,2); Fnew(2,1); Fnew(2,2)];

end
end