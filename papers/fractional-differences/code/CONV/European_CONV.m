function [VB,xB] = European_CONV()
%% European option value by CONV
% Ref. R. Lord, F. Fang, Bervoets, and C.W. Oosterlee; SIAM J. Sci. Compt.,
% (2008), 1678-1705
% 


format long
global r T K S0

alpha = 0;
% alpha is the damping factor, alpha < -1 for a call option

N = 2^8 ;
% number of nodes
Nv = (0:N-1)';


tau = T;

L = sqrt(2*pi*N);
uh = 2*pi/L;
yh = L/N;
u = (Nv-N/2)*uh;
y = (Nv-N/2)*yh;
x = y;
% uh = 2*pi/L   yh = L/N  
% truncation for y: [-L/2,L/2]
% truncation for u: [-N*pi/L,N*pi/L]


s = ones(N,1);
s(2:2:N) = -1;



w = ones(N,1);
w(1) = 0.5;
w(N) = 0.5;
w = w.*s;
% weight for Trapezoidal rule 

ye = log(K/S0) + y;
v = payoff(ye);
v = exp(alpha*ye).*v;



% for m = M-1:-1:M*(1-1/iM)           
% D = ifft(w.*v);
% phiu = phi(tau,-(u-1i*alpha));
% ev = exp(1i*Nv*(ye(1)-x(1))*uh);
% c = exp(-1i*N/2*uh*(ye(1)-x(1)))*fft(ev.*phiu.*D);
% c = s.*c;
% C = exp(-r*tau)*exp(-alpha*x).*c;  
% C = real(C);
% l1 = find(C-payoff(x)>0,1);
% l =l1-1;
% CE = C(l)-payoff(x(l));
% CE1 = C(l1)-payoff(x(l1));
% d = (x(l1)*CE-x(l)*CE1)/(CE-CE1);
% xe = x+d; 
% 
% ev = exp(1i*Nv*(ye(1)-xe(1))*uh);
% c = exp(-1i*N/2*uh*(ye(1)-xe(1)))*fft(ev.*phiu.*D);
% c = s.*c;
% C = exp(-r*tau)*exp(-alpha*xe).*c;
% C =real(C);
% 
% V = max(C,payoff(xe));
% ye = xe;
% v = exp(alpha*xe).*V;
% end


D = ifft(w.*v);
phiu = phi(tau,-(u-1i*alpha));
ev = exp(1i*Nv*(ye(1)-x(1))*uh);
c = exp(-1i*N/2*uh*(ye(1)-x(1)))*fft(ev.*phiu.*D);
c = s.*c;
C = exp(-r*tau)*exp(-alpha*x).*c; 
C = real(C);

%V = max(C,payoff(x));

Ve = C;
v1 = Ve(N/2+1);
load v0.mat
error = abs(v1/v0ref-1.0)

Nvs = N/2-19:N/2+21;
VB = Ve(Nvs);
xB = x(Nvs);
hold on
plot(exp(xB),VB,'b')
plot(exp(xB),payoff(xB),'r')
end


function [y] = payoff(x)
global K S0
y = max(K- S0*exp(x),0); 
end