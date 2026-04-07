function Smindown=HB_SminDown(N,d_A,d_RA,d_B,d_RB)
%calculates the conditional min down entropy of a state N across A RA|B RB
threshold = 10^-5;

cvx_begin sdp quiet
        cvx_precision default;        
        %%% Declare Varaibles 
        variable y hermitian semidefinite;
        %variable y;
        %y>=0;
        minimize(y);
        %%% Constraints
        subject to
        y>=0;
        y*kron(eye(d_A*d_RA),TrX(N,1,[d_A*d_RA,d_B*d_RB]))>= N; %trace out system A
        cvx_end
%y (y< threshold) = 0;
Smindown=-log2(y);

%{
cvx_begin sdp quiet
        cvx_precision default;        
        %%% Declare Varaibles 
        variable Y(d_B*d_RB,d_B*d_RB) hermitian semidefinite;
        %variable y;
        %y>=0;
        minimize(trace(Y));
        %%% Constraints
        subject to
        Y>=0;
        kron(eye(d_A*d_RA),Y)>=N;
        trace(Y)*TrX(N,1,[d_A*d_RA,d_B*d_RB])==Y;
        cvx_end
y=trace(Y);        
y (y< threshold)=0;
Smindown=-log2(y);
%}
end