function fp = pressureForce_u(ec,t,p)

%ec = [ x1 x2; y1 y2];

x1 = ec(1,1); x2 = ec(1,2);
y1 = ec(2,1); y2 = ec(2,2);

fp = p*t/2*[y1-y2
            x2-x1
            y1-y2
            x2-x1];

end