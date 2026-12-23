function Kp = pressureStiffness(t,p)
Kp = p*t/2*[0 1 0 -1
            -1 0 1 0
            0 1 0 -1
            -1 0 1 0];
end