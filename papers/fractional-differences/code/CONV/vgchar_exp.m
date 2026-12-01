function [ psi ] = vgchar_exp(u)
%% 1-d VG characterastic exponent 
global theta sigma nu eta r q

mu = r-q +1/nu*log(1-0.5*sigma^2*nu-theta*nu)-0.5*eta*eta;

psi = 1i*mu*u-1/nu*log(1-1i*theta*nu*u+sigma^2*nu*u.*u/2);
end