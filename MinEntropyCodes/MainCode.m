%Package required: Quantif Package version 0 . 5 . 1 from https://www.dr-qubit.org/matlab.html 
%The code generates the Choi state of a bipartite channel and caculates the uparrow and downarrow conditional min entropy of the Choi matrix as well as the conditional channel min-entropy
%Functions required (apart from quantif package) : HB_Choi,  HB_SminUp, HB_SminDown, HB_SminCond

d_RA=2; %dimension of the Hilbert space isomorphic to A'
d_RB=2; %dimension of the Hilbert space isomorphic to B'
d_A=2; %dimension of the Hilbert space A
d_B=2; %dimension of the Hilbert space B
d=d_A*d_B;

CNOT = [1 0 0 0; 0 1 0 0; 0 0 0 1; 0 0 1 0];
CNOT1 = [0 1 0 0; 1 0 0 0; 0 0 1 0; 0 0 0 1];
CHAD=[1 0 0 0; 0 1 0 0; 0 0 1/sqrt(2) 1/sqrt(2); 0 0 1/sqrt(2) -1/sqrt(2)];
SWAP= [1 0 0 0; 0 0 1 0; 0 1 0 0; 0 0 0 1];
ID=eye(4);

Randch=randChan(4,'choi')/(d_RA*d_RB);
%Randch=(eye(16)/4-Tx(HB_Choi(eye(4)),1,[4,4])/4)/(3);
CNOTch = HB_Choi(CNOT)/(d_RA*d_RB);
SWAPch = HB_Choi(SWAP)/(d_RA*d_RB);
IDch = HB_Choi(ID)/(d_RA*d_RB);
QFT=(1/2)*[
    1   1    1    1;
    1   1i  -1   -1i;
    1  -1    1   -1;
    1  -1i  -1    1i
];
QFTch = HB_Choi(QFT)/(d_RA*d_RB);  %systems are in the order A B RA RB

%U=randV(d_RA*d_RB,d_A*d_B);
%U=SWAP;
%U=CNOT;

nos=50; %number of data points
SminN1=zeros(nos,1);
SminN2=zeros(nos,1);
SminN3=zeros(nos,1);
SchannelCond1=zeros(nos,1);
SchannelCond2=zeros(nos,1);
P=linspace(0,1,nos);
lambda=4*P/3;

% Define unitary list and names
U_list  = {CNOTch, SWAPch, IDch, Randch, QFTch};
U_names = {'CNOT', 'SWAP', 'ID', 'Rand', 'QFT'};

for u = 5 %5:length(U_list)
    disp(u);
    Uch = U_list{u};

    SminN1 = zeros(nos,1);
    SminN2 = zeros(nos,1);
    SchannelCond1 = zeros(nos,1);

    for p = 1:nos

        N1 = HB_NoisyUnitary(P(p), Uch, d);

        N = sysexchange(N1, [2,3], [d_A,d_B,d_RA,d_RB]); systems are now arranged as A, R_A, B, R_B

        SminN1(p) = HB_SminUp(N,d_A,d_RA,d_B,d_RB); %for uparrow conditional min-entropy of the choi state
        SminN2(p) = HB_SminDown(N,d_A,d_RA,d_B,d_RB); %for downarrow conditional min-entropy of the choi state
        SchannelCond1(p) = HB_SminCond(N, d_A,d_RA,d_B,d_RB);

    end

    % Save results
    filename = ['EntropyData_' U_names{u} '.mat'];

    save(filename, ...
         'P', ...
         'SminN1', ...
         'SminN2', ...
         'SchannelCond1', ...
         '-v7');
end
