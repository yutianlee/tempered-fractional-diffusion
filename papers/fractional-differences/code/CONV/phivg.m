function [ cf ] = phivg(t,u)
%% 1-d VG characterastic function
global r q 

r = 0.1;
q = 0.0;
 
theta = -0.14;
sigma = 0.12;
nu = 0.2;

cf = power(1-1i*theta*nu*u+sigma^2*nu*u.*u/2,-t/nu);


end