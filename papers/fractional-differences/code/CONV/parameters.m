clear 
global r q T K c g m y eta
global S0

format long


r = 0.1;
q = 0.0;
T = 1;
K = 1;
S0 = 1;

c = 0.1;
g = 5;
m = 5;
y = 1.7;
eta = 0.0;

tau = T;


%reference value
[v0] = Euro_fft();



%n = 8;
%N = 2^n;
%v1 = European_GC(0,tau);
%err = abs(v1/v0-1.0);


%load v0.mat
%err = abs(v1/v0ref-1.0);

%fprintf('n = %d\n' ,n)
%fprintf('v1 = %e\n',v1)
%fprintf('err = %e\n\n',err)








