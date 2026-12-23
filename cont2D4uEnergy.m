function [KinE,IntE] = cont2D4uEnergy(ec,vel,M,defgradbar,mpara,Jc,t)
E = mpara(1);
nu = mpara(2);
my = E/(2*(1+nu));
Kbulk = E/(3*(1-2*nu));


KinE = vel'*M*vel/2;
IntE = 0;

gp = 1/sqrt(3);

gps = [-gp -gp;gp -gp;gp gp;-gp gp];

for i = 1:4

    xi = gps(i,1);
    eta = gps(i,2);

    Fbar = defgradbar{i};

    Fbar_mat = [Fbar(1) Fbar(2);
                Fbar(3) Fbar(4)];

    w = Kbulk/2*((Jc^2-1)/2-log(Jc)) + ... 
        my/2*(Jc^(-2/3)*(trace(Fbar_mat'*Fbar_mat)+1)-3);

    [~,~,J] = H_B_J(ec,xi,eta);
    J_det = det(J);

    IntE = IntE + w*J_det*t;
end