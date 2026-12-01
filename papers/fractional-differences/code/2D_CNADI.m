%function [Ve] = Euro(J, N)
% compute the European put option value
% J is the number of time steps 
clear
format long

global K T r q1 q2 C1 C2 G1 G2 M1 M2 alpha1 alpha2 a1 a2
global h1 h2 dtau
global pp1 pp2 %d1 d2


T = 1.0;


alpha1 = 1.6;
alpha2 = 1.3;
C1 = 0.1;
C2 = 0.15; 
G1 = 5; 
G2 = 10;
M1 = 5;
M2 = 7; 
a1 = 0.3;
a2 = 0.7;


N = 2^6;  % number of nodes in x
M = 2^6;  % number of nodes in y
xL = -2.0;
xR = 2.0;
yL = -2.0;
yR = 2.0;
h1 = (xR-xL)/N;
h2 = (yR-yL)/M;
xnodes = xL + (1:N-1)*h1; % nodes for x
ynodes = yL + (1:M-1)*h2; % nodes for x

J = M;  % number of nodes in time
dtau = T/J; % time step size

d1 = C1*gamma(-alpha1);
d2 = C2*gamma(-alpha2);
nu1 = d1*((G1+1)^alpha1-G1^alpha1+(M1-1)^alpha1-M1^alpha1);
nu2 = d2*((G2+1)^alpha2-G2^alpha2+(M2-1)^alpha2-M2^alpha2);
pp1 = d1*h1^(-alpha1);
pp2 = d2*h2^(-alpha2);


tic
Sx = exp(-xnodes)';
%Sx = repmat(Sx,M-1,1); 
Sy = exp(-2*ynodes);
%Sy = repmat(Sy,1,N-1);
v0 = bsxfun(@plus,-xnodes',ynodes);
v0 = exp(v0);

[Ax,Ay,Bm,Bn] = matrixA_4th_2d_cnadi(N,M);
%Bxm = 0.5*dtau*repmat(Bx,1,M-1);
%Bym = 0.5*dtau*repmat(By,1,N-1);
B = 0.5*dtau*bsxfun(@plus,Bm,Bn');
coeffx1 = eye(N-1) + 0.5*dtau*Ax;
coeffy1 = eye(M-1) + 0.5*dtau*Ay;
coeffx2 = eye(N-1) - 0.5*dtau*Ax;
coeffy2 = eye(M-1) - 0.5*dtau*Ay;


inv_coeffx2 = inv(coeffx2);
inv_coeffx = inv_coeffx2*coeffx1;
invtran_coeffy2 = (inv(coeffy2))';
tran_coeffy1 = coeffy1';

u = v0*cos(1.0);

Ma12 = (M1+1)^alpha1/gamma(2-alpha1)+(M2+2)^alpha2/gamma(2-alpha2);
Ffact = int_coeffx_2*v0;


for j = 1:J
    j1 = j-1
    Ffact2 = sin(j1*dtau)+sin(j*dtau)+(cos(j1*dtau)+cos(j*dtau))*Ma12;
    %Vtemp = coeffx1\F1;
    utemp = inv_coeffx*Ve*tran_coeffy1 + Ffact2*Ffact;
    %Vtemp = max(Vtemp,0);
    %Vtemp = Vtemp';
    
    %F2 = coeffx2*Vtemp + B;
    %Ve = coeffy2\F2;
    u = utemp*invtran_coeffy2;
    %Ve = max(Ve,0);
    %Va = max(Ve,0);
end


toc

plotxnodes = 7*N/16:9*N/16;
plotynodes = 7*M/16:9*M/16;

S1 = exp(xnodes(plotxnodes));
S2 = exp(ynodes(plotynodes));
uplot = u(plotxnodes,plotynodes);
[NN,MM] = size(V);
vv = V((NN+1)/2,(MM+1)/2)
v0ref = cos(1.0);
error = abs(vv/v0ref-1.0)

hold on
mesh(S2,S1,u)
view(24,25)

