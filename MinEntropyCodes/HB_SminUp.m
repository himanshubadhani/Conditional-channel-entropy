function Smin=HB_SminUp(N,d_A,d_RA,d_B,d_RB)
%calculates the conditional min entropy of the state N across A|B
threshold = 10^-5;
cvx_begin sdp quiet
        cvx_precision default;
        %%% Declare Varaibles 
        variable Y(d_B*d_RB,d_B*d_RB) hermitian semidefinite;
        %%% Cost function
        minimize(trace(Y));
        %%% Constraints
        subject to
        kron(eye(d_A*d_RA),Y)>=N;
        cvx_end
%disp('Y1');
y = trace(Y);
y (y< threshold) = 0;
Smin= -log2(y); 
end