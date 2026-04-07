function N=HB_NoisyUnitary(p,U,d)
%
%Creates a Choi matrix of a channel expressed as a unitray U(input as Choi matrix) with prob 1-p
%and completely depolarising noise p.

%Author: Himanshu Badhani
%Date Created : Feb 22
%Last Edited : Feb 22
%%
%u2=randV(d,d);
%u2=Kaumudi_Choi(u2);
N=p*eye(d*d)/(d*d)+(1-p)*U;
%N=p*u2/d+(1-p)*U;
end