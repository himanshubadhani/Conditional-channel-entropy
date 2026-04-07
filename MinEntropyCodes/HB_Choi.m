function y = Kaumudi_Choi(X)
%gives the Choi matrix of a unitary X
%y = Vectorize(X)*Herm(Vectorize(X));
y=Vectorize(X)*Vectorize(X)';
end