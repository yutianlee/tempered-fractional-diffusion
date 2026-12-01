function [Gx] = G1(xu,tau)
%% Compute the  from fundamental solution via fft (for 1D CGMYe)

%parameters should be different for different data or markets
global r h Nref

N = Nref;

k_vec = 0:N;
nodes = h*k_vec;
L = N*h/2;
xiL = nodes - L;

expnodes = exp(1i*L*nodes);

v = expnodes.*exp(tau*char_exp(xiL));
% w = ones(1,N+1);
% w(2:2:N) = 4;
% w(3:2:N) = 2;
% %v(2:2:N) = 4*v(2:2:N);
% %v(3:2:N) = 2*v(3:2:N);
% v = v.*w/3;

f = real(expnodes.*fft(v)*exp(-1i*L^2))*h;

% % negative x
% v = exp(tau*(char_exp(xiL)));
% v(2:2:N) = 4*v(2:2:N);
% v(3:2:N) = 2*v(3:2:N);
% v = v/3;
% vff = exp(1i*x*L).*fft(v)*h;
% 
% 
% % positive x
% xiL = -xiL;
% v = exp(tau*(char_exp(xiL)));
% v(2:2:N) = 4*v(2:2:N);
% v(3:2:N) = 2*v(3:2:N);
% v = v/3;
% uff = exp(1i*x*L).*fft(v)*h;
% 
%   
% node = [-fliplr(x),x(2:N)];
% 
% f = real([fliplr(vff),uff(2:N)]);
G = 0.15915494309189534560822210096376*exp(-r*tau)*f;
%1/(2*pi)=0.15915494309189534560822210096376;

%Gx = interp1(xiL,G,xu,'linear'); 
Gx = G;

end

