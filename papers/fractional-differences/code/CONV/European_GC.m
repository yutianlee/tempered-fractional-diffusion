function [Ve] = European_GC(x,tau)
%% European option value by the Gauss-Chebshev method

global N
nn = numel(x);

Ve = zeros(nn,1);
tic;
%M = N; % number of nodes for integration
[de,w]=legpts(N,[0,1]);  % Chebshev nodes and weights for [0,S=K]
for k = 1:nn
    zeta =  x(k)-log(de);    % zeta=log(S)-log(de);  S=K=1;    
    Gv = G2(zeta,tau);
    Gv=Gv.*(1-de)./de;
    Ve(k) = w*Gv;
end
toc;

end