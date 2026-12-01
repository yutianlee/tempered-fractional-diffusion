function [Ax,Ay,Bx,By] = matrixA_ADI(N, M)
%--------------------------------------------
% matrix A in the method of characteristic lines
format long

%%%%%%%%%%%%%%%%%%%%% model parameters %%%%%%%%%%%
global K r G1 G2 M1 M2 alpha1 alpha2 
global h1 h2 
global p1 p2 snu1 snu2 seta1 seta2
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

hG_1 = h1*G1;
ehG_1 = exp(hG_1);
hG_2 = h2*G2;
ehG_2 = exp(hG_2);
hM_1 = h1*M1;
ehM_1 = exp(hM_1);
hM_2 = h2*M2;
ehM_2 = exp(hM_2);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% set p=1, q=0;
%
%%%% For x %%%%%%%%
g1p_p = zeros(1,N+1); % g1_{+,p} row vector
g1n_p = g1p_p; % g1_{-,p}
g1p_q = g1p_p; % g1_{+,q}
g1n_q = g1p_p; % g1_{-,q}
w1 = g1p_p; % w1

w1(1) = 1; % w1_0
g1p_p(1) = w1(1)*ehG_1; % g1_{+,1;0}
g1n_p(1) = w1(1)*ehM_1;   % g1_{-,1;0}
g1p_q(1) = w1(1) - power(1-1/ehG_1,alpha1); % g1_{+,0;0}
g1n_q(1) = w1(1) - power(1-1/ehM_1,alpha1); % g1_{-,0;0}

w1(2) = -alpha1; % w1_1
g1p_p(2) = w1(2)-ehG_1*power(1-1/ehG_1,alpha1);   % g1_{+,1;1}
g1n_p(2) = w1(2)-ehM_1*power(1-1/ehM_1,alpha1);   % g1_{-,1;1}
g1p_q(2) = w1(2)/ehG_1; % g1_{+,0;1}
g1n_q(2) = w1(2)/ehM_1; % g1_{-,0;1}

for j = 3:N+1
    w1(j) = (1-(1+alpha1)/(j-1))*w1(j-1); % w1_{j-1}
    %w(j) = (-1)^(j-1)*gamma(1+alpha)/factorial(j-1)/gamma(2+alpha-j); % w1_{j-1}
    g1p_p(j) = w1(j)*exp((2-j)*hG_1); % g1_{+,1;j-1}
    g1n_p(j) = w1(j)*exp((2-j)*hM_1); % g1_{-,1;j-1}
    g1p_q(j) = w1(j)*exp((1-j)*hG_1); % g1_{+,0;j-1}
    g1n_q(j) = w1(j)*exp((1-j)*hM_1); % g1_{-,0;j-1}
end



%%%% For y %%%%%%%%
g2p_p = zeros(1,M+1); % g2_{+,p} row vector
g2n_p = g2p_p; % g2_{-,p}
g2p_q = g2p_p; % g2_{+,q}
g2n_q = g2p_p; % g2_{-,q}
w2 = g2p_p; % w2

w2(1) = 1; % w2_0
g2p_p(1) = w2(1)*ehG_2; % g2_{+,1;0}
g2n_p(1) = w2(1)*ehM_2;   % g2_{-,1;0}
g2p_q(1) = w2(1) - power(1-1/ehG_2,alpha2); % g2_{+,0;0}
g2n_q(1) = w2(1) - power(1-1/ehM_2,alpha2); % g2_{-,0;0}

w2(2) = -alpha2; % w2_1
g2p_p(2) = w2(2)-ehG_2*power(1-1/ehG_2,alpha2);   % g2_{+,1;1}
g2n_p(2) = w2(2)-ehM_2*power(1-1/ehM_2,alpha2);   % g2_{-,1;1}
g2p_q(2) = w2(2)/ehG_2; % g2_{+,0;1}
g2n_q(2) = w2(2)/ehM_2; % g2_{-,0;1}

for j = 3:M+1
    w2(j) = (1-(1+alpha2)/(j-1))*w2(j-1); % w_{j-1}
    %w(j) = (-1)^(j-1)*gamma(1+alpha)/factorial(j-1)/gamma(2+alpha-j); % w_{j-1}
    g2p_p(j) = w2(j)*exp((2-j)*hG_2); % g_{+,1;j-1}
    g2n_p(j) = w2(j)*exp((2-j)*hM_2); % g_{-,1;j-1}
    g2p_q(j) = w2(j)*exp((1-j)*hG_2); % g_{+,0;j-1}
    g2n_q(j) = w2(j)*exp((1-j)*hM_2); % g_{-,0;j-1}
end

%%%%%%%%
g1p = alpha1/2*g1p_p;
g1n = alpha1/2*g1n_p;
g1p(2:N+1) = g1p(2:N+1) + (2-alpha1)/2*g1p_q(1:N);
g1n(2:N+1) = g1n(2:N+1) + (2-alpha1)/2*g1n_q(1:N);

g2p = alpha2/2*g2p_p;
g2n = alpha2/2*g2n_p;
g2p(2:N+1) = g2p(2:M+1) + (2-alpha2)/2*g2p_q(1:M);
g2n(2:N+1) = g2n(2:M+1) + (2-alpha2)/2*g2n_q(1:M);




%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%% matrices A_l, A_r
Axl = zeros(N-1,N-1);
Axr = Axl;
Ayl = zeros(M-1,M-1);
Ayr = Ayl;


g1plr = fliplr(g1p);
Axl(N-1,:) = g1plr(1:N-1);
for m = 1:N-2
    Axl(m,1:m+1) = g1plr(N-m+1:N+1); 
end
Axr(1,:) = g1n(2:N); 
for m = 2:N-1
    Axr(m,m-1:N-1) = g1n(1:N+1-m); 
end

g2plr = fliplr(g2p);
Ayl(M-1,:) = g2plr(1:M-1);
for m = 1:M-2
    Ayl(m,1:m+1) = g2plr(M-m+1:M+1); 
end
Ayr(1,:) = g2n(2:M); 
for m = 2:M-1
    Ayr(m,m-1:M-1) = g2n(1:M+1-m); 
end






Bx = zeros(N-1,1);
if snu1>=0
    fxp = -diag(ones(N-3,1)*snu1,2) + diag(ones(N-2,1)*(4*snu1+seta1),1) + diag(ones(N-2,1)*seta1,-1) - eye(N-1)*(3*snu1+2*seta1+r);
    Ax = p1*(Axl+Axr)+fxp;
    Bx(1) = p1*g1p(1)+seta1;
    Bx = Bx + p1*(g1n(2:N))';    
    Bx = Bx*K;

else
    fxn = diag(ones(N-2,1)*seta1,1) + diag(ones(N-2,1)*(seta1-4*snu1),-1)+diag(ones(N-3,1)*snu1,-2) - eye(N-1)*(-3*snu1+2*seta1+r);
    Ax = p1*(Axl+Axr)+fxn;
    Bx(1) = p1*g1p(1)+seta1-3*snu1;
    Bx = Bx + p1*(g1n(2:N))';    
    Bx = Bx*K;
end

By = zeros(M-1,1);
if snu2>=0
    fyp = -diag(ones(M-3,1)*snu2,2) + diag(ones(M-2,1)*(4*snu2+seta2),1) + diag(ones(M-2,1)*seta2,-1) - eye(M-1)*(3*snu2+2*seta2+r);
    Ay = p2*(Ayl+Ayr)+fyp;
    By(1) = p2*g2p(1)+seta2;
    By = By + p2*(g2n(2:M))';    
    By = By*K;
else
    fyn = diag(ones(M-2,1)*seta2,1) + diag(ones(M-2,1)*(seta2-4*snu2),-1)+diag(ones(M-3,1)*snu2,-2) - eye(M-1)*(-3*snu2+2*seta2+r);
    Ay = p2*(Ayl+Ayr)+fyn;
    By(1) = p2*g2p(1)+seta2-3*snu2;
    By = By + p2*(g2n(2:M))';    
    By = By*K;
end

end

