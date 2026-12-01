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
N = 2^6;  % number of nodes in x
xL = -3;
xR = 3;
h = (xR-xL)/N;
xnodes = xL + (1:N-1)*h; % nodes for x
xnodes = xnodes';


J = N;  % number of nodes in time
dtau = T/J; % time step size

d = C*gamma(-alpha);
nu = d*((G+1)^alpha - G^alpha + (M-1)^alpha - M^alpha);
pp = d*h^(-alpha);
%snu = (r-q-nu)/h;
%seta = eta^2/2/h/h;

xshift =  (-r+q+nu)*dtau;
xbar = xnodes - xshift; % the nodes for \bar{V}

S = exp(xnodes);
payoff = max(K-S,0);


tic

[A,B] = matrixA_4th_1d(N);
B = -pp*B*K*dtau;
B2 = 0.5*B; 

coeffL = eye(N-1) - 0.5*dtau*A;
invL = inv(coeffL);
coeffR = eye(N-1) + 0.5*dtau*A;

coeffL2 = eye(N-1) - 0.25*dtau*A;
invL2 = inv(coeffL2);
coeffR2 = eye(N-1) + 0.25*dtau*A;



Ve = payoff;
Ve_pre = zeros(N-1,4);
Ve_pre(:,4) = Ve;


for j = 3:-1:1
    Vbar = interp1(xnodes,Ve_pre(:,j+1),xbar,'spline','extrap');
    F = coeffR*Vbar + B;    
    Ve1 = invL*F;    
    
    Vbar_temp = interp1(xnodes,Ve_pre(:,j+1),xbar,'spline','extrap');
    F_temp = coeffR2*Vbar_temp + B2;    
    Ve_temp = invL2*F_temp; 
    
    F2 = coeffR2*Ve_temp + B2; 
    Ve2 = invL2*F2; 
    
    Ve_pre(:,j) = max((4*Ve2-Ve1)/3,0);
end


xbar2 = xnodes - 2*xshift;
xbar3 = xnodes - 3*xshift;
xbar4 = xnodes - 4*xshift;

coeffL_bw = 25/12*eye(N-1) - dtau*A;
invL_bw = inv(coeffL_bw);

for j = 4:J
    Ve1bar = interp1(xnodes,Ve_pre(:,1),xbar,'spline','extrap');
    Ve2bar = interp1(xnodes,Ve_pre(:,2),xbar2,'spline','extrap');
    Ve3bar = interp1(xnodes,Ve_pre(:,3),xbar3,'spline','extrap');
    Ve4bar = interp1(xnodes,Ve_pre(:,4),xbar4,'spline','extrap');

    F = 4*Ve1bar - 3*Ve2bar + 4/3*Ve3bar - 1/4*Ve4bar;

    Ve = invL_bw*F;

    Ve_pre(:,2:4) = Ve_pre(:,1:3);
    Ve_pre(:,1) = Ve;
end

toc

v2 = Ve(N/2);
 

%load v_euro_1
%load v_euro_3
%load v_euro_5
%load v_euro_7
%load v_euro_8
%load v_euro_9
%v0ref = 0.255551585966150 N=2^13;%0.255550660723323 N=2^12;%0.2561304395812247; % alpha=1.8,fft,N=2^23
%v0ref = 0.182566730000254 N=2^10;%0.182555433020207 N=2^9;%0.1825733213550936;% alpha=1.7,fft,N=2^23
%v0ref = 0.137414738344123 N=2^13;%0.137414635479570 N=2^12;% alpha=1.6
%v0ref = 0.106512752540199 N=2^10;%0.106498453446983 N=2^9 %0.1065157775241620; % alpha=1.5,fft,N=2^23
%v0ref = 0.0839800202108266 N=2^13;%0.0839798713864162 N=2^12;% alpha=1.4
%v0ref = 0.0668378440880849 N=2^10;%0.0668205264109830 N=2^9;%0.06684185613807986; % alpha=1.3, fft, N=2^23
%v0ref = 0.04273719927344723; % alpha=1.1,fft,N=2^23
v0ref = (16*0.137412170629797 - 0.137399223407821)/15;

error = abs(v2/v0ref-1.0);

fprintf('N=%d\n', N)
fprintf('v2=%e\n', v2)
fprintf('error=%e\n', error)


hold on
plot(S,Ve)
% plot(S,Ve1)
% plot(S,Ve2)
plot(S,payoff);
%axis([0.9 1.1 0 0.5]);
% interp1(S,Ve,1)
%end



