function Me = cont2D4m(ec, t, rho)

gp = 1/sqrt(3);

gps = [-gp -gp;gp -gp;gp gp;-gp gp];

Me = zeros(8);

for i = 1:4
    xi = gps(i,1);
    eta = gps(i,2);
    
    N1 = (xi-1)*(eta-1)/4;
    N2 = -(xi+1)*(eta-1)/4;
    N3 = (xi+1)*(eta+1)/4;
    N4 = -(xi-1)*(eta+1)/4;

    N = [N1 0  N2 0  N3 0  N4 0
         0  N1 0  N2 0  N3 0  N4];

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



    Me = Me + (N'*N)*rho*J_det*t;
end