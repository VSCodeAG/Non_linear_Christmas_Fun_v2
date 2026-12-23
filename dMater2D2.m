function D = dMater2D2(flag, mpara, defgrad)
E = mpara(1);
nu = mpara(2);

my = E/(2*(1+nu));

Kbulk = E/(3*(1-2*nu));
Eye = eye(3);

D = cell(4,1);

for gp = 1:4
    defgradgp = defgrad{gp};

    F = [defgradgp(1) defgradgp(2);
    defgradgp(3) defgradgp(4)];

    C = F'*F;
    J = det(F);

    Cinv = eye(2)/C;

    I1C = trace(C) + 1;

    a1 = Kbulk*J^2+2*my/9*J^(-2/3)*I1C;
    a2 = 2*my/3*J^(-2/3);
    a3 = my/3*J^(-2/3)*I1C-Kbulk/2*(J^2-1);

    Dfunc = @(I,J,K,L) a1*Cinv(I,J)*Cinv(K,L) - a2*(Eye(I,J)*Cinv(K,L) + Cinv(I,J)*Eye(K,L)) ...
    + a3*(Cinv(I,K)*Cinv(J,L)+Cinv(I,L)*Cinv(J,K));


    D1111 = Dfunc(1,1,1,1);
    D1122 = Dfunc(1,1,2,2);
    D1112 = Dfunc(1,1,1,2);
    D2211 = Dfunc(2,2,1,1);
    D2222 = Dfunc(2,2,2,2);
    D2212 = Dfunc(2,2,1,2);
    D1211 = Dfunc(1,2,1,1);
    D1222 = Dfunc(1,2,2,2);
    D1212 = Dfunc(1,2,1,2);

    D{gp} = [D1111 D1122 D1112;
             D2211 D2222 D2212;
             D1211 D1222 D1212];

    if flag == 2
        Dgp = D{gp};
        D1111 = pushforward(1, 1, 1, 1, defgradgp, Dgp);
        D1122 = pushforward(1, 1, 2, 2, defgradgp, Dgp);
        D1112 = pushforward(1, 1, 1, 2, defgradgp, Dgp);
        D2211 = D1122; %D ursprunglig är symmetrisk
        D2222 = pushforward(2, 2, 2, 2, defgradgp, Dgp);
        D2212 = pushforward(2, 2, 1, 2, defgradgp, Dgp);
        D1211 = D1112;
        D1222 = D2212;
        D1212 = pushforward(1, 2, 1, 2, defgradgp, Dgp);

        D{gp} = [D1111 D1122 D1112;
                 D2211 D2222 D2212;
                 D1211 D1222 D1212];
    end

end