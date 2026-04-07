function Smin=HB_SminCond(N,d_A,d_RA,d_B,d_RB)
%calculates the conditional min entropy of a channel N (fed as a Choi
%matrix) across A|B

threshold = 10^-5;
cvx_begin sdp quiet
        cvx_precision default;
        %%% Declare Varaibles 
        variable Y(d_B*d_RB,d_B*d_RB) hermitian semidefinite;
        %%% Cost function
        minimize(trace(Y));
        %%% Constraints
        subject to
        kron(eye(d_A*d_RA),Y)>= N;
        TrX(Y,1,[d_B,d_RB])==trace(Y)*eye(d_RB)/d_RB;
        cvx_end
%disp('Y');Y
y = trace(Y);
y (y< threshold) = 0;
Smin= -log2(y*d_RA);
end