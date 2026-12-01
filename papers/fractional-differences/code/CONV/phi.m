function [ cf ] = phi(t,u)
%% 1-d CGMYe characterastic function
global r q eta 
global c g m y  

eta2 = eta*eta;
cy = c*gamma(-y);
my = power(m-1i*u,y)-power(m,y);
gy = power(g+1i*u,y)-power(g,y);

my1 = power(m-1,y)-power(m,y);
gy1 = power(g+1,y)-power(g,y);
mu = r - q - cy*(my1+gy1)-0.5*eta2; % the drift term
cf = exp((1i*u*mu+cy*(my+gy)-0.5*eta2*u.*u)*t);


% global theta sigma nu 
% 
% mu = r-q +1/nu*log(1-0.5*sigma^2*nu-theta*nu)-0.5*eta2;
% cf = exp(1i*u*mu*t).*power(1-1i*theta*nu*u+sigma^2*nu*u.*u/2,-t/nu);


end