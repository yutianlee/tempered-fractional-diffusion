function []=approximation()

format long

global iM

iM = 4;


global r q eta K T
r = 0.1;
q = 0.0;
eta = 0.0;
K = 1.0;
T = 1.0;

tau = T/iM;

% global c g m y 
% c = 0.1;
% g = 5;
% m = 5;
% y = 1.8;



global theta sigma nu
% theta = -0.14;
% nu = 0.2;
% sigma = 0.12;
theta = 0.0;
nu = 0.5;
sigma = 0.4;


[VA,b,xB] = American();

exp(b) 
ct = vgc_approx(tau)

VEb = European_fft(b,tau);
VEx = European_fft(xB',tau);
Delta = ct-1-(K-VEb)*ct/exp(b)

Vapp = VEx-1/ct*exp(ct*xB+(1-ct)*b)*(1+Delta);  
%Vapp = VEb-1/ct*exp(b)*(1+Delta);

%et = -1/ct*exp(ct*xB+(1-ct)*b)*(1+Delta)

%Euro = VEx(21)
%appr = Vapp(21)
appr = Vapp(31)
CONV = VA(31)
err = abs(appr/CONV-1.0) 


plot(exp(xB),Vapp,'b')
end