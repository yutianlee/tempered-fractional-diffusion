function [G] = G2(xu,tau)
%% use Guass-Chebshev quadrature to evaluate the fundamental solution $G$

global r N

n = numel(xu);
G = zeros(n,1);

D = N/8;
   %D = 128*32;
   %N = D*8;

%%%%% Chebshev for [0,D] %%%%%%%%%%%%%%%

[xi,w] = chebpts(N+1,[0,D]);
for k =1:n
    if xu(k)>=4
        G(k) = 0;
    else    
    G(k)=w*(f(xi,xu(k),tau)+f(-xi,xu(k),tau));
    end
end


G = max(G,0);
G = exp(-r*tau)*0.5/pi*G;



end

%%%%%%%% itegrand %%%%%%%%%% 
function f = f(xi,xu,tau)
x = tau*char_exp(xi);
f = exp(1i*xi*xu+x);
f = real(f);
end