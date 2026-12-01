function [VA,xB,va] = American()
global S0
M = 32;

tic

[V1,~] = Bermudan(M);
[V2,xB] = Bermudan(2*M);
%V3 = Bermudan(4*M);
%V4 = Bermudan(8*M);
%V5 = Bermudan(16*M);

%N0 = 130;
% v1 = V1(N0);
% v2 = V2(N0);
% v3 = V3(N0);
% 
% 
% ga1 = log((v2-v1)/(v3-v2))/log(2);
% 
% fprintf('ga1 = %f\n',ga1);

%VA = (2^ga1*V3-V2)/(2^ga1-1.0);

VA = 2*V2-V1;
toc

hold on
plot(S0*exp(xB),VA)
plot(S0*exp(xB),payoff(xB),'r')


%%%%%%%% b(t)%%%%%%%%%%

%nn = find(VA-payoff(xB)>0,1,'first');

%b = xB(nn);


va = VA(102);
%varef = 0.10829098; % alpha=1.8
varef = 0.04834191; % alpha=1.5
err = abs(va/varef-1.0);

%save('V.mat','V1','V2','V3','VA')

fprintf('va = %e\n', va);
fprintf('error = %e\n', err);



end

function ga = k0(v1,v2,v3,k)
%ga = v2+(v2-v1)/(2^k-1)-v3-(v3-v1)/(4^k-1);

kp = 2^k;
kp2 = kp^2;
ga = (kp*v2-v1)/(kp2*v3-v1)-(kp-1)/(kp2-1);
end

function [y] = payoff(x)
global K S0
y = max(K - S0*exp(x),0); 
end