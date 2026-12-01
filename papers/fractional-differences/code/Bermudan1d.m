function [Vb] = Bermudan1d(J,N)
% compute the European put option value
% J is the number of time steps 
%clear
format long

global K T r q C G M alpha eta S0
global h dtau
global d p nu snu seta

S0 = 1.0;
K = 1.0;
T = 0.1250;
r = 0.1; 
q = 0.0;

alpha = 1.8;
C = 0.1; 
G = 5; 
M = 5; 
eta = 0.0;

%N = 2^12;  % number of nodes in x
xL = -4.0;
xR = 4.0;
h = (xR-xL)/N;
xnodes = xL + (1:N-1)'*h; % nodes for x


%J = 128;  % number of nodes in time
dtau = T/J; % time step size

d = C*gamma(-alpha);
nu = d*((G+1)^alpha-G^alpha+(M-1)^alpha-M^alpha)+.5*eta^2;
p = d*h^(-alpha);
snu = (r-q-nu)/2/h;
seta = eta^2/2/h/h;

%S = S0*exp(xnodes);


%tic

[A,B] = matrixA(N);
B = B*dtau;

% backward Eular
% coeffM = eye(N-1)-dtau*A;
% Crank-Nicolson
coeffMl = eye(N-1)-0.5*dtau*A;
coeffMr = eye(N-1)+0.5*dtau*A;
invM = inv(coeffMl);


y_epsilon = log(K/S0);
ye = xnodes + y_epsilon;
Vb = payoff(ye);

for j = 1:J
    xe = ye;
%     F = Vb + B;   % backward Eular
    F = coeffMr*Vb + B;  % C-N
    Vc = invM*F;
    
    l1 = find(Vc - payoff(xe)>0,1);
    l = l1 - 1;
    CE = Vc(l) - payoff(xe(l));
    CE1 = Vc(l1) - payoff(xe(l1));
    d = (xe(l1)*CE - xe(l)*CE1)/(CE-CE1);
    x_epsilon = d - xe(l);
    xe = xe + x_epsilon; 
    
    Vbxe = interp1(ye,Vb,xe,'spline','extrap');
%     F = Vbxe + B;  % backward Eular
    F = coeffMr*Vbxe + B;  % C-N    
    Vc = invM*F;
    
    Vb = max(Vc,payoff(xe));
    ye = xe;
end

%toc

Vb = interp1(xe,Vb,xnodes,'spline','extrap');

%hold on
%plot(exp(xnodes),Ve)
%S = S0*exp(xnodes);
% plot(S,Vb)
% plot(S,payoff(xnodes));
% axis([0.2 2 0 1]);
% v0 = Vb(N/2);

end

function [y] = payoff(x)
global S0 K

y = max(K-S0*exp(x),0);

end
