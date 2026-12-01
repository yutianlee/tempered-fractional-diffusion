function [ ct ] = vgc_approx(tau)
format long 

global r q eta
global eta2 k At
global theta sigma nu


eta2 = eta^2;
mu = -1/nu*log(1-sigma^2*nu/2-theta*nu)+eta2;
k = r-q-mu

At = 1-exp(-r*tau)
remainder=At*(1-At)
%%%%%%%%%%%%%%%%% The secant method to solve c(t)
tol = 1e-5;

tn = theta*nu;
sn = sigma^2*nu;
root1=(-tn-sqrt(tn^2+2*sn))/sn;
root2=(-tn+sqrt(tn^2+2*sn))/sn;

c1 = 0.9999999*root1;
c2 = 0.99999*root2;
fc1 = fc(c1);
fc2 = fc(c2);
ik=0;   % the itetation index
dfc = fc2-fc1;
dc = c2-c1;



myfun = @(c) fc(c);
c0 = 0.999999*root1;
ct = fzero(myfun,c0);

% while (abs(dfc)>=tol&&abs(dc)>tol)&&(ik<20)
%    %fprintf('entering iteration:  ik=%d \n',ik); 
%    ik = ik+1;  
%    ctemp = c2-fc2*dc/dfc;
%    c1 = c2;
%    fc1 = fc2;
%    c2 = ctemp;
%    fc2 = fc(c2);
%    dfc = fc2-fc1;
%    dc = c2-c1;  
%    fprintf('dg=%f, dc = %f \n',abs(dfc),abs(dc)); 
%    fprintf('c1=%f, c2 = %f \n',c1,c2);
% end
% 
% ct = real(c2);


end


function f =fc(ct)
global eta2 k At r
global sigma nu theta 
ct2 = ct.*ct;
f = 0.5*eta2*ct2-1/nu*log(1-sigma^2*nu/2*ct2-theta*nu*ct)+k*ct-r/At;
end