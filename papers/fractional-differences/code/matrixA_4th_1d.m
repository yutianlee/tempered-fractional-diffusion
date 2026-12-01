function [A,B] = matrixA_4th_1d(N)
%--------------------------------------------
% matrix A of 1-D Crank-Nicolson
format long

%%%%%%%%%%%%%%%%%%%%% model parameters %%%%%%%%%%%
global G M alpha
global h 
global pp r %seta 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

hG = h*G;
%ehG = exp(hG);
hM = h*M;
%ehM = exp(hM);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% set p = [1,0,-2,2];
p1 = 1;
p2 = 0;
p3 = -1;
p4 = 2;

[gp_p1, gn_p1, gp_p2, gn_p2, gp_p3, gn_p3, gp_p4, gn_p4] = deal(zeros(1,N+1));

pmax = max([p1,p2,p3,p4,1]);

w = zeros(1,N+pmax); % w
q = w;

w(1) = 1; % w_0
% w(2) = -alpha; % w_1
q(1) = 1.5^alpha; % q_0
gp_p1(1) = q(1)*exp(p1*hG); % g_{+,p1;0}
gn_p1(1) = q(1)*exp(p1*hM);   % g_{-,p1;0}
gp_p2(1) = q(1)*exp(p2*hG); % g_{+,p2;0}
gn_p2(1) = q(1)*exp(p2*hM);   % g_{-,p2;0}
gp_p3(1) = q(1)*exp(p3*hG);   % g_{+,p3;0}
gn_p3(1) = q(1)*exp(p3*hM);   % g_{-,p3;0}
gp_p4(1) = q(1)*exp(p4*hG); % g_{+,p4;0}
gn_p4(1) = q(1)*exp(p4*hM);   % g_{-,p4;0}

for j = 2:N+pmax
    w(j) = (1-(1+alpha)/(j-1))*w(j-1); % w_{j-1}
    sumtemp = 0;
    for i = 0:j-1
        sumtemp = sumtemp+3^(-i)*w(i+1)*w(j-i);
    end
    q(j) = (1.5^alpha)*sumtemp; % q_{j-1}
    gp_p1(j) = q(j)*exp((1+p1-j)*hG); % g_{+,p1;j-1}
    gn_p1(j) = q(j)*exp((1+p1-j)*hM); % g_{-,p1;j-1}
    gp_p2(j) = q(j)*exp((1+p2-j)*hG); % g_{+,p2;j-1}
    gn_p2(j) = q(j)*exp((1+p2-j)*hM); % g_{-,p2;j-1}
    gp_p3(j) = q(j)*exp((1+p3-j)*hG);
    gn_p3(j) = q(j)*exp((1+p3-j)*hM);
    gp_p4(j) = q(j)*exp((1+p4-j)*hG); % g_{+,p4;j-1}
    gn_p4(j) = q(j)*exp((1+p4-j)*hM); % g_{-,p4;j-1}
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%lambda
sump = p1 + p2 + p3 + p4;

lambda1 = (-9*alpha-4*alpha*(sump-p1)-6*p2*p3*p4)/(6*(p1-p2)*(p1-p3)*(p1-p4));
lambda2 = (-9*alpha-4*alpha*(sump-p2)-6*p1*p3*p4)/(6*(p2-p1)*(p2-p3)*(p2-p4));
lambda3 = (-9*alpha-4*alpha*(sump-p3)-6*p1*p2*p4)/(6*(p3-p1)*(p3-p2)*(p3-p4));
lambda4 = (-9*alpha-4*alpha*(sump-p4)-6*p1*p2*p3)/(6*(p4-p1)*(p4-p2)*(p4-p3));



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%% matrices Ap, An

[cp_p1,rp_p1] = cr_shifted(p1,gp_p1,N);
[cn_p1,rn_p1] = cr_shifted(p1,gn_p1,N);
[cp_p2,rp_p2] = cr_shifted(p2,gp_p2,N);
[cn_p2,rn_p2] = cr_shifted(p2,gn_p2,N);
[cp_p3,rp_p3] = cr_shifted(p3,gp_p3,N);
[cn_p3,rn_p3] = cr_shifted(p3,gn_p3,N);
[cp_p4,rp_p4] = cr_shifted(p4,gp_p4,N);
[cn_p4,rn_p4] = cr_shifted(p4,gn_p4,N);

Ga = (3/2-2*exp(-hG)+1/2*exp(-2*hG))^alpha;
Ma = (3/2-2*exp(-hM)+1/2*exp(-2*hM))^alpha;

cp_p1(1) = cp_p1(1)-exp(p1*hG)*Ga;
rp_p1(1) = rp_p1(1)-exp(p1*hG)*Ga;
cn_p1(1) = cn_p1(1)-exp(p1*hM)*Ma;
rn_p1(1) = rn_p1(1)-exp(p1*hM)*Ma;

cp_p2(1) = cp_p2(1)-exp(p2*hG)*Ga;
rp_p2(1) = rp_p2(1)-exp(p2*hG)*Ga;
cn_p2(1) = cn_p2(1)-exp(p2*hM)*Ma;
rn_p2(1) = rn_p2(1)-exp(p2*hM)*Ma;

cp_p3(1) = cp_p3(1)-exp(p3*hG)*Ga;
rp_p3(1) = rp_p3(1)-exp(p3*hG)*Ga;
cn_p3(1) = cn_p3(1)-exp(p3*hM)*Ma;
rn_p3(1) = rn_p3(1)-exp(p3*hM)*Ma;

cp_p4(1) = cp_p4(1)-exp(p4*hG)*Ga;
rp_p4(1) = rp_p4(1)-exp(p4*hG)*Ga;
cn_p4(1) = cn_p4(1)-exp(p4*hM)*Ma;
rn_p4(1) = rn_p4(1)-exp(p4*hM)*Ma;


vc_p = lambda1*cp_p1+lambda2*cp_p2+lambda3*cp_p3+lambda4*cp_p4;
vc_n = lambda1*cn_p1+lambda2*cn_p2+lambda3*cn_p3+lambda4*cn_p4;
vr_p = lambda1*rp_p1+lambda2*rp_p2+lambda3*rp_p3+lambda4*rp_p4;
vr_n = lambda1*rn_p1+lambda2*rn_p2+lambda3*rn_p3+lambda4*rn_p4;


Ap = toeplitz(vc_p,vr_p);
An = toeplitz(vr_n,vc_n);

A = pp*(Ap+An) - r*eye(N-1);

max(real(eig(A)))



%H = diag(ones(N-2,1)*seta,1)+ diag(ones(N-2,1)*seta,-1)+ eye(N-1)*(-2*seta-r);


[B1, B2, B3, B4] = deal(zeros(N-1,1));

for i = 1:N-1
    B1(i) = sum(gp_p1(i+1+p1:N+1));
    B2(i) = sum(gp_p2(i+1+p2:N+1));
    B3(i) = sum(gp_p3(i+1+p3:N+1));
    B4(i) = sum(gp_p4(i+1+p4:N+1));
end

B = lambda1*B1 + lambda2*B2 + lambda3*B3 + lambda4*B4;
    
end


function [vc,vr] = cr_shifted(p,q,N)
vc = zeros(1,N-1);
vr = vc;

if (p <= 0)
    vc(1-p:N-1) = q(1:N+p-1);
    if (p == 0)
        vr(1) = q(1);
    end
else
    vc = q(1+p:N+p-1);
    vr(1:p+1) = q(p+1:-1:1);
end
    
end