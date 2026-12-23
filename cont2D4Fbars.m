function [defgrad,defgradbar,Jc] = cont2D4Fbars(ec,edinc,defgrado,Jco)

gp = 1/sqrt(3);

gps = [-gp -gp;gp -gp;gp gp;-gp gp];

defgrad = cell(4,1);
defgradbar = cell(4,1);

[H, ~, ~] = H_B_J(ec, 0, 0);

du_c = H*edinc(:);

dFc = [1 + du_c(1)   du_c(2);
     du_c(3)   1 + du_c(4)];

Jc_rel = det(dFc);
Jc = Jc_rel*Jco;

for i = 1:4
    F_vec = defgrado{i};
    F_old = [F_vec(1) F_vec(2) 0
        F_vec(3) F_vec(4) 0
        0 0 1];

    xi = gps(i,1);
    eta = gps(i,2);

    dNdxi = 1/4*[eta-1
        1-eta
        eta+1
        -1-eta];
    dNdeta = 1/4*[xi-1
        -1-xi
        xi+1
        1-xi];
    dxdxi = ec(1,:)*dNdxi;
    dxdeta = ec(1,:)*dNdeta;
    dydxi = ec(2,:)*dNdxi;
    dydeta = ec(2,:)*dNdeta;

    J = [dxdxi dxdeta;dydxi dydeta];
    
    dN1 = (J')\[dNdxi(1);dNdeta(1)];
    dN2 = (J')\[dNdxi(2);dNdeta(2)];
    dN3 = (J')\[dNdxi(3);dNdeta(3)];
    dN4 = (J')\[dNdxi(4);dNdeta(4)];

    H = [dN1(1) 0 dN2(1) 0 dN3(1) 0 dN4(1) 0
        dN1(2) 0 dN2(2) 0 dN3(2) 0 dN4(2) 0
        0 dN1(1) 0 dN2(1) 0 dN3(1) 0 dN4(1)
        0 dN1(2) 0 dN2(2) 0 dN3(2) 0 dN4(2)];
    du = H*edinc;

    dF = [1+du(1) du(2) 0
        du(3) 1+du(4) 0
        0 0 1];

    F = dF*F_old;


    defgrad{i} = [F(1,1);F(1,2);F(2,1);F(2,2)];
    J_det = det(F);
    alpha = (Jc/J_det)^(1/2);
    defgradbar{i} = alpha*[F(1,1);F(1,2);F(2,1);F(2,2)];
end