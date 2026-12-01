function [VB,xB] = Bermudan(M)
%% Bermudan option value for by CONV
% Ref. R. Lord, F. Fang, Bervoets, and C.W. Oosterlee; SIAM J. Sci. Compt.,
% (2008), 1678-1705
% 


format long
global r T K S0
%global yh

% parameters set in the file parameter.m


% the spot Stock price

alpha = 0.0;
% alpha is the damping factor, alpha < -1 for a call option

N = 2^14;
tau = T/M;
Nv = (0:N-1)';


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
s(2:2:N+1) = -1;



w = ones(N,1);
w(1) = 0.5;
w(N) = 0.5;
w = w.*s;


epsilon_y = log(K/S0);

ye = epsilon_y + y;
xe = x;
V = payoff(ye);


for m = M-1:-1:1    
    v = V.*exp(alpha*ye);
    D = ifft(w.*v);
    phiu = phi(tau,-(u-1i*alpha));
    ev = exp(1i*Nv*(ye(1)-xe(1))*uh);
    c = exp(-1i*N/2*uh*(ye(1)-xe(1)))*fft(ev.*phiu.*D);
    c = real(c);
    c = s.*c;
    C = exp(-r*tau)*exp(-alpha*xe).*c; 
    
    l1 = find(C - payoff(xe)>0,1);
    l = l1-1;
    CE = C(l)-payoff(xe(l));
    CE1 = C(l1)-payoff(xe(l1));
    d = (x(l1)*CE - x(l)*CE1)/(CE-CE1);
    xe = x + d; 
    
    ev = exp(1i*Nv*(ye(1)-xe(1))*uh);
    c = exp(-1i*N/2*uh*(ye(1)-xe(1)))*fft(ev.*phiu.*D);
    c = real(c);
    c = s.*c;
    C = exp(-r*tau)*exp(-alpha*xe).*c;
    V = max(C,payoff(xe));
    ye = xe;
end
v = exp(alpha*ye).*V;
D = ifft(w.*v);
phiu = phi(tau,-(u-1i*alpha));
ev = exp(1i*Nv*(ye(1)-x(1))*uh);
c = exp(-1i*N/2*uh*(ye(1)-x(1)))*fft(ev.*phiu.*D);
c = real(c);
c = s.*c;
C = exp(-r*tau)*exp(-alpha*x).*c; 
V = max(C,payoff(x));

Nvs = N/2-100:N/2+100;
VB = V(Nvs);
xB = x(Nvs);
hold on
plot(S0*exp(xB),VB,'b')
plot(S0*exp(xB),payoff(xB),'r')
axis([0.5,1.5, 0, 1])
%plot(exp(xB),payoff(xB),'r')
end


function [y] = payoff(x)
global K S0
y = max(K - S0*exp(x),0); 
end