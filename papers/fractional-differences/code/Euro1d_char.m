%function [Ve] = Euro1d_char(J,N)
% compute the European put option value
% J is the number of time steps 

%clear
format long

global K T r q C G M alpha %eta
global h dtau 
global pp nu %d snu seta

K = 1.0;
T = 1.0;
r = 0.10; 
q = 0.0;

alpha = 1.6;
C = 0.1; 
G = 5; 
M = 5; 
%eta = 0.0;

%n = 10;
N = 2^9;  % number of nodes in x
xL = -3;
xR = 3;
h = (xR-xL)/N;
xnodes = xL + (1:N-1)*h; % nodes for x
xnodes = xnodes';


J = N^2;  % number of nodes in time
dtau = T/J; % time step size

d = C*gamma(-alpha);
nu = d*((G+1)^alpha - G^alpha + (M-1)^alpha - M^alpha);
pp = d*h^(-alpha);
%snu = (r-q-nu)/h;
%seta = eta^2/2/h/h;

xbar = xnodes - (-r+q+nu)*dtau; % the nodes for \bar{V}

S = exp(xnodes);
payoff = max(K-S,0);


tic

[A,B] = matrixA_4th_1d(N);
B = -pp*B*K*dtau;

coeffL = eye(N-1) - 0.5*dtau*A;
invL = inv(coeffL);
coeffR = eye(N-1) + 0.5*dtau*A;

Ve = payoff;


for j = 1:J
    Vbar = interp1(xnodes,Ve,xbar,'spline','extrap');
    %Vbar = interp1(xnodes,Ve,xbar);
    F = coeffR*Vbar + B;    
    %Ve = coeffM\F;
    Ve = invL*F;    
    %Ve = max(Ve,0);
end

toc

v2 = Ve(N/2);
 

%load v_euro_1
%load v_euro_3
%load v_euro_5
%load v_euro_7
%load v_euro_8
%load v_euro_9
%v0ref = 0.255392837255587 N=2^10;%0.255392116628732 N=2^9;%0.2561304395812247; % alpha=1.8,fft,N=2^23
%v0ref = 0.182566730000254 N=2^10;%0.182555433020207 N=2^9;%0.1825733213550936;% alpha=1.7,fft,N=2^23
%v0ref = 0.106512752540199 N=2^10;%0.106498453446983 N=2^9 %0.1065157775241620; % alpha=1.5,fft,N=2^23
%v0ref = 0.0668378440880849 N=2^10;%0.0668205264109830 N=2^9;%0.06684185613807986; % alpha=1.3, fft, N=2^23
%v0ref = 0.04273719927344723; % alpha=1.1,fft,N=2^23
v0ref = (16*0.137412170629797 - 0.137399223407821)/15;

error = abs(v2/v0ref-1.0);

fprintf('N=%d\n', N)
fprintf('v2=%e\n', v2)
fprintf('error=%e\n', error)


hold on
plot(S,Ve)
plot(S,payoff);
axis([0.2 1.5 0 1]);
% interp1(S,Ve,1)
%end



