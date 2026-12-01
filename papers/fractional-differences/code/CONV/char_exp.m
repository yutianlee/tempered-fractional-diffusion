function [ psi ] = char_exp(xi)
%% 1-d CGMYe characterastic exponent

global r q c g m y eta

eta2=eta*eta;

cy = c*gamma(-y);
my = power(m-1i*xi,y)-power(m,y);
gy = power(g+1i*xi,y)-power(g,y);

my1 = power(m-1,y)-power(m,y);
gy1 = power(g+1,y)-power(g,y);
b = r - q - cy*(my1+gy1)-0.5*eta2; % the drift term

psi = 1i*xi*b+cy*(my+gy)-0.5*eta2*xi.*xi;



% global r q theta sigma nu eta 
%  eta2=eta*eta;
% mu = r-q +1/nu*log(1-0.5*sigma^2*nu-theta*nu)-0.5*eta2;
% 
% psi = 1i*mu*xi-1/nu*log(1-1i*theta*nu*xi+sigma^2*nu*xi.*xi/2);
end