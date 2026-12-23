function Ke = cont2D4Fbare(ec,t,D,stress)

P = [1 1 0];
[~,Bc,~] = H_B_J(ec,0,0);
bc = P*Bc;

gp = 1/sqrt(3);

gps = [-gp -gp;gp -gp;gp gp;-gp gp];

Ke = zeros(8);

for i = 1:4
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
    J_det = det(J);
    dN1 = (J')\[dNdxi(1);dNdeta(1)];
    dN2 = (J')\[dNdxi(2);dNdeta(2)];
    dN3 = (J')\[dNdxi(3);dNdeta(3)];
    dN4 = (J')\[dNdxi(4);dNdeta(4)];

    B = [dN1(1) 0 dN2(1) 0 dN3(1) 0 dN4(1) 0
        0 dN1(2) 0 dN2(2) 0 dN3(2) 0 dN4(2)
        dN1(2) dN1(1) dN2(2) dN2(1) dN3(2) dN3(1) dN4(2) dN4(1)];
    H = [dN1(1) 0 dN2(1) 0 dN3(1) 0 dN4(1) 0
        dN1(2) 0 dN2(2) 0 dN3(2) 0 dN4(2) 0
        0 dN1(1) 0 dN2(1) 0 dN3(1) 0 dN4(1)
        0 dN1(2) 0 dN2(2) 0 dN3(2) 0 dN4(2)];
    
    S = stress{i};
    R = [S(1) S(3) 0 0
        S(3) S(2) 0 0
        0 0 S(1) S(3)
        0 0 S(3) S(2)];
    Di = D{i};

    q = 1/2*(Di*P');
    b = P*B;
    Ke = Ke + (B'*Di*B*J_det + H'*R*H*J_det + B'*q*(bc-b)*J_det)*t;
end