close all, clear all, clc
% Example 6.1. HMJS página 160, 161 e outras de DLMI
h=1.5; N=2; Lamb = [-2 2;1 -1];
A = {[0 1 0;0 0 1; 0 -5 -9],[0 1 0;0 0 1; 9 -5 -9]};
B = {[0 0 1]',[0 0 2]'};
E = [0 0 1]'; Eu = 1; Cz = [1 1 1]; Dz=1;
pi_ = [0.25 0.75];
F1=[A{1} B{1};zeros(size(Cz)) zeros(size(Dz))];
F2=[A{2} B{2};zeros(size(Cz)) zeros(size(Dz))];
G=[Cz Dz]; 
Jc = [E; zeros(size(Dz))];Jd = [zeros(size(E)); 1];
x0 = [0 0 1]';
Lamb = [-2 2;1 -1];
[nx,nu] = size(B{1}); nc = nx+nu; 
Ix = [eye(nx);zeros(nu,nx)];

% % Exemplo 6.1 (a)
% np=8; eta=h/np;
% Exemplo 6.1 (b)
np=32; eta=h/np;

LMIs=[];

opts = sdpsettings;
opts.solver = 'lmilab';
opts.tol = 1e-6;
opts.lmilab.maxiter = 500;
opts.value = 1;

Wc1 = sdpvar(1,1,'symmetric');
Wc2 = sdpvar(1,1,'symmetric');
Wd1 = sdpvar(1,1,'symmetric');
Wd2 = sdpvar(1,1,'symmetric');

for p=1:np+1 % t = [0,h]
Q1{p} = sdpvar(nc,nc,'symmetric');
Q2{p} = sdpvar(nc,nc,'symmetric');
S12{p} = sdpvar(nc,nc,'symmetric');
S21{p} = sdpvar(nc,nc,'symmetric');
% eq 6.31 -> (6.31) > 0
eq6_31_1 = [S12{p}+Q1{p} Q1{p};Q1{p} Q2{p}];
eq6_31_2 = [S21{p}+Q2{p} Q2{p};Q2{p} Q1{p}];

LMIs =[LMIs, eq6_31_1>=0, eq6_31_2>=0];
end


for p=1:np, %t = [0,h)
 dQ1 = (Q1{p+1}-Q1{p})/eta;
 dQ2 = (Q2{p+1}-Q2{p})/eta;
 
% eq 6.39 -> (6.39) < 0
% L(qQ,Q{p})
eq_6_39_1 = [-dQ1+(Q1{p}*F1')+(Q1{p}*F1')'+Lamb(1,2)*S12{p} (G*Q1{p})';(G*Q1{p}) -eye(nu)];
% L(qQ,Q{p+1})
eq_6_39_2 = [-dQ1+(Q1{p+1}*F1')+(Q1{p+1}*F1')'+Lamb(1,2)*S12{p+1} (G*Q1{p+1})';(G*Q1{p+1}) -eye(nu)];

LMIs =[LMIs, eq_6_39_1<=0, eq_6_39_2<=0];

% eq 6.39 -> (6.39) < 0
% L(qQ,Q{p})
eq_6_39_1 = [-dQ2+(Q2{p}*F2')+(Q2{p}*F2')'+Lamb(2,1)*S21{p} (G*Q2{p})';(G*Q2{p}) -eye(nu)];
% L(qQ,Q{p+1})
eq_6_39_2 = [-dQ2+(Q2{p+1}*F2')+(Q2{p+1}*F2')'+Lamb(2,1)*S21{p+1} (G*Q2{p+1})';(G*Q2{p+1}) -eye(nu)];

LMIs =[LMIs, eq_6_39_1<=0, eq_6_39_2<=0];
end
% eq (6.40) 
LMIs=[LMIs, Q1{1}>=0, Ix'*(Q1{1} - Q1{end})*Ix >= 0];
LMIs=[LMIs, Q2{1}>=0, Ix'*(Q2{1} - Q2{end})*Ix >= 0];

% Wc 
LMIs = [LMIs, [Wc1 Jc'; Jc Q1{end}]>=0];
LMIs = [LMIs, [Wc2 Jc'; Jc Q2{end}]>=0];
% Wd 
LMIs = [LMIs, [Wd1 Jd'; Jd Q1{1}]>=0];
LMIs = [LMIs, [Wd2 Jd'; Jd Q2{1}]>=0];

obj = pi_(1)*(trace(Wc1)+trace(Wd1))+pi_(2)*(trace(Wc2)+trace(Wd2));

optimize(LMIs, obj, opts)

gopt2 = value(obj),
Q10 = value(Q1{1});        %Q10 value
P10 = inv(Q10); V10 = P10(1:nx,nx+1:end);
Xh10 = P10(nx+1:end,nx+1:end);
L1 = - Xh10\V10';

Q20 = value(Q2{1});        %Q20 value
P20 = inv(Q20); V20 = P20(1:nx,nx+1:end);
Xh20 = P20(nx+1:end,nx+1:end);
L2 = - Xh20\V20';
La = [L1;L2];

trials = 100; % N# of trials
Xtrial = []; 
tk = 0:h:25;

% Exemplo de aplicação usando ode45
for n=1:trials
xt=[]; xk=x0; uk=0; t=[]; z=0;
for k=1:length(tk)
    time = h*(k-1):h/np:h*k;
    % Markov
    if rand > pi_(1), L = La(1,:); At = A{1}; Bt = B{1};
    else, L = La(2,:); At = A{2}; Bt = B{2}; end
    
    if k==1, wc=1; wd=1; else wc=0; wd=0; end
    uk(k) = L*xk(:,k)+(Eu)*wd;
    [T,X] = ode45(@(t,x) At*x + Bt*uk(k) + E*wc,time,xk(:,k));
    t=[t;T]; xt = [xt; X]; xk(:,k+1) = X(end,:)';
end
z = Cz*xt';
Z{n} = z;
Uk{n} = uk;

end

figure(1)
subplot(211),
for n=1:trials
plot(t,abs(Z{n}.^2),'r-.','linewidth',0.5), hold on
end
plot(t,abs(z.^2),'b','linewidth',2), grid, ylabel('z(t)'), xlabel('t')
axis([0 25 -2 2])
subplot(212),
stairs(tk,uk,'b','linewidth',2), grid, ylabel('u[k]'),xlabel('t(h)')
axis([0 tk(end) -4 4])

%% Segunda parte

close all, clear all, clc
% Example 6.2 Geromel página 167
A1 = [0 1 0; 0 0 1;1 -5 -9]; E1 = [0 0 1]';
A2 = [0 1 0; 0 0 1;0 -5 -9]; E2 = [0 0 2]';
Cy1 = [1 0 0];Cy2 = [0 0 1];
Ey1=5; Ey2=1;
Cz = [0 1 0];
h=1.5; np=64; eta =h/np;

[nz,nx]=size(Cz); ny = size(Cy1,1);
Lamb=[-1 1;2 -2]; 
pi0 = [0.75 0.25];

% Inicializando Yalmip
opts = sdpsettings;
% opts.solver = 'sedumi';
opts.tol = 1e-5;
% opts.lmilab.maxiter = 100;
opts.verbose = 1;

Wd1 = sdpvar(1,1,'symmetric');
Wd2 = sdpvar(1,1,'symmetric');
Kd1 = sdpvar(nx, ny);
Kd2 = sdpvar(nx, ny); 
for p=1:np+1, % t = [0, h]
X1{p} = sdpvar(nx,nx,'symmetric');
X2{p} = sdpvar(nx,nx,'symmetric');
end
LMIs = [];
% eq. (6.60) -> (6.60) < 0
for p=1:np, % t = [0, h)
dX1 = (X1{p+1}-X1{p})/eta;
dX2 = (X2{p+1}-X2{p})/eta;
% A1
% Lyap(dX,X(p))
eq660_1 = [dX1+(A1'*X1{p})+(A1'*X1{p})'+Lamb(1,1)*X1{p}+Lamb(1,2)*X2{p} Cz';Cz -eye(nz)];
% Lyap(dX,X(p))
eq660_2 = [dX1+(A1'*X1{p+1})+(A1'*X1{p+1})'+Lamb(1,1)*X1{p+1}+Lamb(1,2)*X2{p+1} Cz';Cz -eye(nz)];
LMIs = [LMIs,eq660_1<=0,eq660_2<=0];
% A2
% Lyap(dX,X(p))
eq660_1 = [dX2+(A2'*X2{p})+(A2'*X2{p})'+Lamb(2,1)*X1{p}+Lamb(2,2)*X2{p} Cz';Cz -eye(nz)];
% Lyap(dX,X(p))
eq660_2 = [dX2+(A2'*X2{p+1})+(A2'*X2{p+1})'+Lamb(2,1)*X1{p+1}+Lamb(2,2)*X2{p+1} Cz';Cz -eye(nz)];
LMIs = [LMIs,eq660_1<=0,eq660_2<=0];
end
eq661_1 = [X1{end} X1{1}+Cy1'*Kd1';(X1{1}+Cy1'*Kd1')' X1{1}];
eq661_2 = [X2{end} X2{1}+Cy2'*Kd2';(X2{1}+Cy2'*Kd2')' X2{1}];
LMIs = [LMIs,eq661_1>=0,eq661_2>=0];

% Wd
eq_wd1 = [Wd1 (Kd1*Ey1)';(Kd1*Ey1) X1{1}];
eq_wd2 = [Wd2 (Kd2*Ey2)';(Kd2*Ey2) X2{1}];

LMIs = [LMIs,eq_wd1>=0,eq_wd2>=0];

obj = pi0(1)*(trace(E1'*X1{end}*E1)+trace(Wd1))+...
      pi0(2)*(trace(E2'*X2{end}*E2)+trace(Wd2));

optimize(LMIs, obj, opts)
gopt2 = value(obj),
%
X10 = value(X1{1});  %X10 value
X20 = value(X2{1});  %X20 value
Kd1 = value(Kd1);    %Kd1 value
Kd2 = value(Kd2);    %Kd2 value

Bd1 = -X10\Kd1;
Bd2 = -X20\Kd2;

Bd = [Bd1 Bd2]

% Continuação do código #############################################

trials = 100;
Tfinal = 45;
tk = 0:h:Tfinal;
Pmarkov = expm(Lamb*h);

ERRO = cell(trials,1);
ZE   = cell(trials,1);
ZHAT = cell(trials,1);
TT   = cell(trials,1);

for n = 1:trials

    % Modo inicial conforme pi0 = [0.75 0.25]
    if rand <= pi0(1)
        modo = 1;
    else
        modo = 2;
    end

    % Seleção inicial do modo
    if modo == 1
        At  = A1;
        Et  = E1;
        Cyt = Cy1;
        Eyt = Ey1;
        Bdt = Bd1;
    else
        At  = A2;
        Et  = E2;
        Cyt = Cy2;
        Eyt = Ey2;
        Bdt = Bd2;
    end

    % Impulso contínuo: entra como condição inicial
    x  = Et;
    xh = zeros(nx,1);

    ttotal  = [];
    xtotal  = [];
    xhtotal = [];

    for k = 1:length(tk)-1

        % Impulso discreto apenas em k = 1
        if k == 1
            wd = 1;
        else
            wd = 0;
        end

        % Correção discreta do filtro no instante de amostragem
        y  = Cyt*x + Eyt*wd;
        xh = xh + Bdt*(y - Cyt*xh);

        time = tk(k):h/np:tk(k+1);

        % Evolução contínua sem wc constante
        [T,X]  = ode45(@(t,x)  At*x,  time, x);
        [~,XH] = ode45(@(t,xh) At*xh, time, xh);

        xtotal  = [xtotal; X];
        xhtotal = [xhtotal; XH];
        ttotal  = [ttotal; T];

        x  = X(end,:)';
        xh = XH(end,:)';

        % Atualização Markoviana
        r = rand;
        if modo == 1
            if r <= Pmarkov(1,1)
                modo = 1;
            else
                modo = 2;
            end
        else
            if r <= Pmarkov(2,1)
                modo = 1;
            else
                modo = 2;
            end
        end

        % Atualiza matrizes do novo modo
        if modo == 1
            At  = A1;
            Cyt = Cy1;
            Eyt = Ey1;
            Bdt = Bd1;
        else
            At  = A2;
            Cyt = Cy2;
            Eyt = Ey2;
            Bdt = Bd2;
        end
    end

    ze   = Cz*xtotal';
    zhat = Cz*xhtotal';
    erro = ze - zhat;

    ERRO{n} = abs(erro).^2;
    ZE{n}   = ze;
    ZHAT{n} = zhat;
    TT{n}   = ttotal;
end

figure

subplot(2,1,1)
hold on; grid on
for n = 1:trials
    plot(TT{n}, ERRO{n}, 'r:', 'LineWidth', 0.5)
end
plot(TT{end}, ERRO{end}, 'b', 'LineWidth', 2)
xlabel('t')
ylabel('|z_e(t)-\hat{z}_e(t)|^2')
axis([0 Tfinal 0 0.4])

subplot(2,1,2)
plot(TT{end}, ZE{end}, 'r--', 'LineWidth', 2)
hold on; grid on
plot(TT{end}, ZHAT{end}, 'b', 'LineWidth', 2)
xlabel('t')
ylabel('z_e , \hat{z}_e')
axis([0 Tfinal 0 0.8])

%% Terceira Parte

close all, clear all, clc

% Example 6.3 - Book Geromel, página 172
A1 = [0 1 0; 0 0 1; 0 -5 -9];
A2 = [0 1 0; 0 0 1; 9 -5 -9];
B1 = [0 0 1]'; B2 = [0 0 2]';
E  = [0; 0; 1]; Eu = 1;
E1 = E + B1 * Eu;
E2 = E + B2 * Eu;
Cz = [1 1 1; 0 0 0]; Dz = [0; 1];
Cy = [1 0 0]; Ey = 1;
Lamb = [-2 2; 1 -1];
pi0 = [0.25 0.75];


h=1.5; np=32; eta =h/np;
[nz,nx]=size(Cz); ny = size(Cy,1);

% Inicializando Yalmip
opts = sdpsettings;
%opts.solver = 'sedumi';
opts.tol = 1e-7;
% opts.lmilab.maxiter = 100;
opts.verbose = 1;

Wd1 = sdpvar(1,1,'symmetric');
Wd2 = sdpvar(1,1,'symmetric');
Kd1 = sdpvar(nx, ny);
Kd2 = sdpvar(nx, ny); 

% % Variável (Zbi)
Zb1 = 0.8*eye(nx);
Zb2 = 0.8*eye(nx);
Zb1 = care(A1,B1,Cz'*Cz+Lamb(1,1)*Zb1+Lamb(1,2)*Zb2,Dz'*Dz,Cz'*Dz),
Zb2 = care(A2,B2,Cz'*Cz+Lamb(2,1)*Zb1+Lamb(2,2)*Zb2,Dz'*Dz,Cz'*Dz),
% 
% Zb1 = sdpvar(nx,nx,'symmetric');
% Zb2 = sdpvar(nx,nx,'symmetric');
% 
% LMI1 = [A1'*Zb1+Zb1*A1 + Cz'*Cz + Lamb(1,1)*Zb1+Lamb(1,2)*Zb2 (Dz'*Cz + B1'*Zb1)';
%        (Dz'*Cz + B1'*Zb1) Dz'*Dz];
%    
% LMI2 = [A2'*Zb2+Zb2*A2 + Cz'*Cz + Lamb(2,1)*Zb1+Lamb(2,2)*Zb2 (Dz'*Cz + B2'*Zb2)';
%        (Dz'*Cz + B2'*Zb2) Dz'*Dz];
% 
% LMIs =[LMI1>=0, LMI2>=0, Zb1>=0, Zb2>=0];
% obj = [];
% optimize(LMIs,obj,opts)
% 
% Zb1 = value(Zb1),
% Zb2 = value(Zb2),
% 


for p=1:np+1, % t = [0, h]
X1{p} = sdpvar(nx,nx,'symmetric');
X2{p} = sdpvar(nx,nx,'symmetric');
end
LMIs = [];
% eq. (6.60) -> (6.60) < 0
for p=1:np, % t = [0, h)
dX1 = (X1{p+1}-X1{p})/eta;
dX2 = (X2{p+1}-X2{p})/eta;
% A1
% Lyap(dX,X(p))
eq675_1 = [dX1+(A1'*X1{p})+(A1'*X1{p})'+Lamb(1,1)*X1{p}+Lamb(1,2)*X2{p} Cz';Cz -eye(nz)];
% Lyap(dX,X(p))
eq675_2 = [dX1+(A1'*X1{p+1})+(A1'*X1{p+1})'+Lamb(1,1)*X1{p+1}+Lamb(1,2)*X2{p+1} Cz';Cz -eye(nz)];
LMIs = [LMIs,eq675_1<=0,eq675_2<=0];
% A2
% Lyap(dX,X(p))
eq675_1 = [dX2+(A2'*X2{p})+(A2'*X2{p})'+Lamb(2,1)*X1{p}+Lamb(2,2)*X2{p} Cz';Cz -eye(nz)];
% Lyap(dX,X(p))
eq675_2 = [dX2+(A2'*X2{p+1})+(A2'*X2{p+1})'+Lamb(2,1)*X1{p+1}+Lamb(2,2)*X2{p+1} Cz';Cz -eye(nz)];
LMIs = [LMIs,eq675_1<=0,eq675_2<=0];
end
eq676_1 = [X1{end} X1{1}+Cy'*Kd1' Zb1;(X1{1}+Cy'*Kd1')' X1{1} Zb1;Zb1 Zb1 Zb1];
eq676_2 = [X2{end} X2{1}+Cy'*Kd2' Zb2;(X2{1}+Cy'*Kd2')' X2{1} Zb2;Zb2 Zb2 Zb2];
LMIs = [LMIs,eq676_1>=0,eq676_2>=0];

% Wd
eq_wd1 = [Wd1 (Kd1*Ey)';(Kd1*Ey) X1{1}];
eq_wd2 = [Wd2 (Kd2*Ey)';(Kd2*Ey) X2{1}];

LMIs = [LMIs,eq_wd1>=0,eq_wd2>=0];

obj = pi0(1)*(trace(E1'*X1{end}*E1)+trace(Wd1))+...
      pi0(2)*(trace(E2'*X2{end}*E2)+trace(Wd2));

optimize(LMIs, obj, opts)
gopt2 = value(obj),


X10 = value(X1{1});  %X10 value
X20 = value(X2{1});  %X20 value
Kd1 = value(Kd1);    %Kd1 value
Kd2 = value(Kd2);    %Kd2 value


Cc1 = -inv(Dz'*Dz)*(Dz'*Cz+B1'*Zb1);
Cc2 = -inv(Dz'*Dz)*(Dz'*Cz+B2'*Zb2);
Ac1 = A1 + B1*Cc1;
Ac2 = A1 + B1*Cc2;
Bd1 = (Zb1-X10)\Kd1; Bd2 = (Zb2-X20)\Kd2;
Ad1 = eye(nx) - Bd1*Cy; Ad2 = eye(nx) - Bd2*Cy;

Cc = [Cc1;Cc2]

Bd =[Bd1'; Bd2']

%% Quarta Parte

close all, clear all, clc

% Example 6.3 - Book Geromel
A1 = [0 1 0; 0 0 1; 0 -5 -9];
A2 = [0 1 0; 0 0 1; 9 -5 -9];
B1 = [0 0 1]'; B2 = [0 0 2]';
E  = [0; 0; 1]; Eu = 1;
E1 = E + B1 * Eu;
E2 = E + B2 * Eu;
Cz = [1 1 1; 0 0 0]; Dz = [0; 1];
Cy = [1 0 0]; Ey = 1;
Lamb = [-2 2; 1 -1];
pi0 = [0.25 0.75];


h=1.5; np=32; eta =h/np;
[nz,nx]=size(Cz); ny = size(Cy,1);

% Determinando Zb na equação de riccati - 1a LMIs
setlmis([])
count = 0;

% Variável (Zbi)
Zb1 = lmivar(1,[nx 1]);
Zb2 = lmivar(1,[nx 1]);

count=count+1;
lmiterm([-count 1 1 Zb1],A1',1,'s');
lmiterm([-count 1 1 0],Cz'*Cz);
lmiterm([-count 1 1 Zb1],Lamb(1,1),1);
lmiterm([-count 1 1 Zb2],Lamb(1,2),1);
lmiterm([-count 2 1 0],Dz'*Cz);
lmiterm([-count 2 1 Zb1],B1',1);
lmiterm([-count 2 2 0],Dz'*Dz);

count=count+1;
lmiterm([-count 1 1 Zb2],A2',1,'s');
lmiterm([-count 1 1 0],Cz'*Cz);
lmiterm([-count 1 1 Zb1],Lamb(2,1),1);
lmiterm([-count 1 1 Zb2],Lamb(2,2),1);
lmiterm([-count 2 1 0],Dz'*Cz);
lmiterm([-count 2 1 Zb2],B2',1);
lmiterm([-count 2 2 0],Dz'*Dz);

count=count+1;
lmiterm([-count 1 1 Zb1],1,1);
count=count+1;
lmiterm([-count 1 1 Zb2],1,1);



lmisys = getlmis;
options = [0 0 0 0 0];
[copt,xopt]=feasp(lmisys,options,-1);

Zb1 = dec2mat(lmisys,xopt,Zb1),
Zb2 = dec2mat(lmisys,xopt,Zb2),

% Variável (Zbi)
% Zb1 = 0.8*eye(nx);
% Zb2 = 0.8*eye(nx);
% Zb1 = care(A1,B1,Cz'*Cz+Lamb(1,1)*Zb1+Lamb(1,2)*Zb2,Dz'*Dz,Cz'*Dz),
% Zb2 = care(A2,B2,Cz'*Cz+Lamb(2,1)*Zb1+Lamb(2,2)*Zb2,Dz'*Dz,Cz'*Dz),

% Initializing LMIs
setlmis([])
count = 0;
for p=1:np+1
X1{p} = lmivar(1,[nx 1]);
X2{p} = lmivar(1,[nx 1]);
end
Kd1 = lmivar(2,[nx ny]);
Kd2 = lmivar(2,[nx ny]);

Wd1 = lmivar(1,[1 1]);
Wd2 = lmivar(1,[1 1]);

% (6.75) -> (6.65) < 0 
for p=1:np
% A1
% lyap(dX,X(p))
count = count + 1;
lmiterm([count 1 1 X1{p+1}],1/eta,1);
lmiterm([count 1 1 X1{p}],-1/eta,1);
lmiterm([count 1 1 X1{p}],A1',1,'s');
lmiterm([count 1 1 X1{p}],Lamb(1,1),1);
lmiterm([count 1 1 X2{p}],Lamb(1,2),1);
lmiterm([count 1 2 0],Cz');
lmiterm([count 2 2 0],-1);

% lyap(dX,X(p+1))
count = count + 1;
lmiterm([count 1 1 X1{p+1}],1/eta,1);
lmiterm([count 1 1 X1{p}],-1/eta,1);
lmiterm([count 1 1 X1{p+1}],A1',1,'s');
lmiterm([count 1 1 X1{p+1}],Lamb(1,1),1);
lmiterm([count 1 1 X2{p+1}],Lamb(1,2),1);
lmiterm([count 1 2 0],Cz');
lmiterm([count 2 2 0],-1);

% A2
% lyap(dX,X(p))
count = count + 1;
lmiterm([count 1 1 X2{p+1}],1/eta,1);
lmiterm([count 1 1 X2{p}],-1/eta,1);
lmiterm([count 1 1 X2{p}],A2',1,'s');
lmiterm([count 1 1 X1{p}],Lamb(2,1),1);
lmiterm([count 1 1 X2{p}],Lamb(2,2),1);
lmiterm([count 1 2 0],Cz');
lmiterm([count 2 2 0],-1);

% lyap(dX,X(p+1))
count = count + 1;
lmiterm([count 1 1 X2{p+1}],1/eta,1);
lmiterm([count 1 1 X2{p}],-1/eta,1);
lmiterm([count 1 1 X2{p+1}],A2',1,'s');
lmiterm([count 1 1 X1{p+1}],Lamb(2,1),1);
lmiterm([count 1 1 X2{p+1}],Lamb(2,2),1);
lmiterm([count 1 2 0],Cz');
lmiterm([count 2 2 0],-1);
end

% (6.76) -> 0 < (6.76)
count = count + 1;
lmiterm([-count 1 1 X1{end}],1,1);
lmiterm([-count 1 2 X1{1}],1,1);
lmiterm([-count 2 1 Kd1],1,Cy);
lmiterm([-count 2 2 X1{1}],1,1);
lmiterm([-count 1 3 0],Zb1);
lmiterm([-count 2 3 0],Zb1);
lmiterm([-count 3 3 0],Zb1);

count = count + 1;
lmiterm([-count 1 1 X2{end}],1,1);
lmiterm([-count 1 2 X2{1}],1,1);
lmiterm([-count 2 1 Kd2],1,Cy);
lmiterm([-count 2 2 X2{1}],1,1);
lmiterm([-count 1 3 0],Zb2);
lmiterm([-count 2 3 0],Zb2);
lmiterm([-count 3 3 0],Zb2);



% (6.62) -> 0 < (6.62) (Wdi) 
count = count + 1;
lmiterm([-count 1 1 Wd1],1,1);
lmiterm([-count 2 1 Kd1],1,Ey);
lmiterm([-count 2 2 X1{1}],1,1);

count = count + 1;
lmiterm([-count 1 1 Wd2],1,1);
lmiterm([-count 2 1 Kd2],1,Ey);
lmiterm([-count 2 2 X2{1}],1,1);




lmisys = getlmis;
nvar = decnbr(lmisys);
c = zeros(nvar,1);
for j=1:nvar
    Xh1 = defcx(lmisys,j,X1{end});
    Xh2 = defcx(lmisys,j,X2{end});
    
    wd1 = defcx(lmisys,j,Wd1);
    wd2 = defcx(lmisys,j,Wd2);
    
    c(j) = pi0(1)*(trace(E1'*Xh1*E1) + trace(wd1))+...
           pi0(2)*(trace(E2'*Xh2*E2) + trace(wd2));
end
options = [0 200 0 0 0];
[copt,xopt] = mincx(lmisys,c,options);
gopt2 = copt,

X10 = dec2mat(lmisys,xopt,X1{1});  %X10 value
X20 = dec2mat(lmisys,xopt,X2{1});  %X20 value
Kd1 = dec2mat(lmisys,xopt,Kd1);    %Kd1 value
Kd2 = dec2mat(lmisys,xopt,Kd2);    %Kd2 value


% Cc1 = -inv(Dz'*Dz)*(Dz'*Cz+B1'*Zb1);
% Cc2 = -inv(Dz'*Dz)*(Dz'*Cz+B2'*Zb2);
% Ac1 = A1 + B1*Cc1;
% Ac2 = A2 + B2*Cc2;
% Bd1 = (Zb1-X10)\Kd1; Bd2 = (Zb2-X20)\Kd2;
% Ad1 = eye(nx) - Bd1*Cy; Ad2 = eye(nx) - Bd2*Cy;
% 
% Cc = [Cc1;Cc2]
% 
% Bd =[Bd1'; Bd2']


Cc1 = -((Dz'*Dz)\(Dz'*Cz + B1'*Zb1));
Cc2 = -((Dz'*Dz)\(Dz'*Cz + B2'*Zb2));

Ac1 = A1 + B1*Cc1;
Ac2 = A2 + B2*Cc2;   % IMPORTANTE: aqui era o erro

Bd1 = (Zb1-X10)\Kd1;
Bd2 = (Zb2-X20)\Kd2;

Ad1 = eye(nx) - Bd1*Cy;
Ad2 = eye(nx) - Bd2*Cy;

Cc = [Cc1; Cc2]
Bd = [Bd1'; Bd2']

% Simulacao da Figura 6.2
rng(1)

T = 15;
dt = 1e-3;
t = 0:dt:T;
Nt = length(t);

nsim = 100;
sampleStep = round(h/dt);

Acell  = {A1,A2};
Bcell  = {B1,B2};
Ecell  = {E1,E2};
Cccell = {Cc1,Cc2};
Accell = {Ac1,Ac2};
Adcell = {Ad1,Ad2};
Bdcell = {Bd1,Bd2};

for i = 1:2
    Fcell{i} = [Acell{i}, Bcell{i}*Cccell{i};
                zeros(nx), Accell{i}];

    Phicell{i} = expm(Fcell{i}*dt);
end

% Probabilidade de transicao da cadeia de Markov em um passo dt
Pdt = expm(Lamb*dt);

znorm2 = zeros(nsim,Nt);
zsample = zeros(nz,Nt);

for r = 1:nsim

    % modo inicial conforme pi0
    if rand <= pi0(1)
        modo = 1;
    else
        modo = 2;
    end

    % impulso inicial nos canais continuo e discreto
    x = Ecell{modo};
    xhat = zeros(nx,1);

    y0 = Cy*x + Ey;
    xhat = Adcell{modo}*xhat + Bdcell{modo}*y0;

    psi = [x; xhat];

    for k = 1:Nt

        x = psi(1:nx);
        xhat = psi(nx+1:end);

        u = Cccell{modo}*xhat;
        z = Cz*x + Dz*u;

        znorm2(r,k) = norm(z,2)^2;

        if r == 1
            zsample(:,k) = z;
        end

        if k == Nt
            break
        end

        % evolucao continua no modo atual
        psi = Phicell{modo}*psi;

        % sorteio da cadeia de Markov
        q = rand;
        if q > Pdt(modo,modo)
            modo = 3 - modo;
        end

        % salto discreto do controlador nos instantes de amostragem
        if mod(k,sampleStep) == 0
            x = psi(1:nx);
            xhat = psi(nx+1:end);

            y = Cy*x;  % sem novo impulso apos k = 0
            xhat = Adcell{modo}*xhat + Bdcell{modo}*y;

            psi = [x; xhat];
        end
    end
end

% Graficos
figure('Color','w')

subplot(2,1,1)
plot(t,znorm2','r:','LineWidth',0.4)
hold on
plot(t,mean(znorm2,1),'b','LineWidth',2.5)
grid on
xlim([0 T])
ylim([0 400])
ylabel('||z(t)||_2^2')
title('Desempenho do controlador - Monte Carlo')

subplot(2,1,2)
plot(t,zsample(1,:),'b--','LineWidth',2)
hold on
plot(t,zsample(2,:),'r','LineWidth',2)
grid on
xlim([0 T])
ylim([-10 20])
xlabel('t')
ylabel('z_1, z_2')
legend('z_1','z_2')



%% Python
% 
% 
% # -- coding: utf-8 --
% # Tradução MATLAB-like para Python + CVXPY do Exemplo 6.1 (HMJS)
% # close all, clear all, clc  -> não necessário em Python
% 
% import numpy as np
% import cvxpy as cp
% from scipy.integrate import solve_ivp
% import matplotlib.pyplot as plt
% 
% # -----------------------------
% # Dados do exemplo
% # -----------------------------
% h = 1.5
% ## Exemplo (a): 
% #np_steps = 8  # (eta = h/np)
% # Exemplo (b):
% np_steps = 32  # (eta = h/np)
% eta = h / np_steps
% 
% Lamb = np.array([[-2.0,  2.0],
%                  [ 1.0, -1.0]])
% 
% A1 = np.array([[0, 1, 0],
%                [0, 0, 1],
%                [0, -5, -9]], dtype=float)
% A2 = np.array([[0, 1, 0],
%                [0, 0, 1],
%                [9, -5, -9]], dtype=float)
% A_list = [A1, A2]
% 
% B1 = np.array([[0], [0], [1]], dtype=float)
% B2 = np.array([[0], [0], [2]], dtype=float)
% B_list = [B1, B2]
% 
% E = np.array([[0], [0], [1]], dtype=float)
% Eu = 1.0
% Cz = np.array([[1, 1, 1]], dtype=float)
% Dz = np.array([[1]], dtype=float)
% 
% pi_ = np.array([0.25, 0.75])  # "probabilidades" usadas no sorteio de modo na simulação
% 
% # Matrizes compostas
% # F1 = [A{1} B{1}; 0 0 0 0]
% # F2 = [A{2} B{2}; 0 0 0 0]
% # G  = [Cz Dz]
% F1 = np.block([[A_list[0], B_list[0]],
%                [np.zeros((Cz.shape[0], A1.shape[1])), np.zeros((Dz.shape[0], Dz.shape[1]))]])
% F2 = np.block([[A_list[1], B_list[1]],
%                [np.zeros((Cz.shape[0], A2.shape[1])), np.zeros((Dz.shape[0], Dz.shape[1]))]])
% G = np.hstack((Cz, Dz))
% 
% Jc = np.vstack((E, np.zeros_like(Dz)))  # [E; 0]
% Jd = np.vstack((np.zeros_like(E), np.array([[1.0]])))  # [0; 1]
% 
% x0 = np.array([[0.0], [0.0], [1.0]])
% 
% nx = B_list[0].shape[0]  # 3
% nu = B_list[0].shape[1]  # 1
% nc = nx + nu             # 4
% 
% Ix = np.vstack((np.eye(nx), np.zeros((nu, nx))))
% 
% # -----------------------------
% # Variáveis de decisão (CVXPY)
% # -----------------------------
% # Escalares
% Wc1 = cp.Variable((1,1), PSD=True)
% Wc2 = cp.Variable((1,1), PSD=True)
% Wd1 = cp.Variable((1,1), PSD=True)
% Wd2 = cp.Variable((1,1), PSD=True)
% 
% # Matrizes indexadas por p=1..np_steps+1 (usaremos 0..np_steps em Python)
% Q1 = [cp.Variable((nc, nc), symmetric=True) for _ in range(np_steps + 1)]
% Q2 = [cp.Variable((nc, nc), symmetric=True) for _ in range(np_steps + 1)]
% S12 = [cp.Variable((nc, nc), symmetric=True) for _ in range(np_steps + 1)]
% S21 = [cp.Variable((nc, nc), symmetric=True) for _ in range(np_steps + 1)]
% 
% constraints = []
% 
% # eq 6.31 -> (6.31) > 0   (blocos PSD)
% for p in range(np_steps + 1):
%     blk1 = cp.bmat([[S12[p] + Q1[p], Q1[p]],
%                     [Q1[p],          Q2[p]]])
%     blk2 = cp.bmat([[S21[p] + Q2[p], Q2[p]],
%                     [Q2[p],          Q1[p]]])
%     constraints += [blk1 >> 0, blk2 >> 0]
% 
% # eq 6.39 -> (6.39) < 0  para p = 1..np_steps (aqui 0..np_steps-1)
% for p in range(np_steps):
%     dQ1 = (Q1[p+1] - Q1[p]) / eta
%     dQ2 = (Q2[p+1] - Q2[p]) / eta
% 
%     # Para modo 1 (usa F1, Lamb(1,2))
%     TL_1_p   = -dQ1 + (Q1[p]   @ F1.T) + (Q1[p]   @ F1.T).T + Lamb[0,1]*S12[p]
%     TR_1_p   = (G @ Q1[p]).T
%     BL_1_p   =  (G @ Q1[p])
%     BR_1_p   = -np.eye(nu)
%     M1_p = cp.bmat([[TL_1_p, TR_1_p],
%                     [BL_1_p, BR_1_p]])
%     constraints += [M1_p << 0]
% 
%     TL_1_p1  = -dQ1 + (Q1[p+1] @ F1.T) + (Q1[p+1] @ F1.T).T + Lamb[0,1]*S12[p+1]
%     TR_1_p1  = (G @ Q1[p+1]).T
%     BL_1_p1  =  (G @ Q1[p+1])
%     BR_1_p1  = -np.eye(nu)
%     M1_p1 = cp.bmat([[TL_1_p1, TR_1_p1],
%                      [BL_1_p1, BR_1_p1]])
%     constraints += [M1_p1 << 0]
% 
%     # Para modo 2 (usa F2, Lamb(2,1))
%     TL_2_p   = -dQ2 + (Q2[p]   @ F2.T) + (Q2[p]   @ F2.T).T + Lamb[1,0]*S21[p]
%     TR_2_p   = (G @ Q2[p]).T
%     BL_2_p   =  (G @ Q2[p])
%     BR_2_p   = -np.eye(nu)
%     M2_p = cp.bmat([[TL_2_p, TR_2_p],
%                     [BL_2_p, BR_2_p]])
%     constraints += [M2_p << 0]
% 
%     TL_2_p1  = -dQ2 + (Q2[p+1] @ F2.T) + (Q2[p+1] @ F2.T).T + Lamb[1,0]*S21[p+1]
%     TR_2_p1  = (G @ Q2[p+1]).T
%     BL_2_p1  =  (G @ Q2[p+1])
%     BR_2_p1  = -np.eye(nu)
%     M2_p1 = cp.bmat([[TL_2_p1, TR_2_p1],
%                      [BL_2_p1, BR_2_p1]])
%     constraints += [M2_p1 << 0]
% 
% # eq (6.40): Q1{1}>=0, Ix'*(Q1{1} - Q1{end})*Ix >= 0  e idem para Q2
% constraints += [Q1[0] >> 0,
%                 Ix.T @ (Q1[0] - Q1[-1]) @ Ix >> 0]
% constraints += [Q2[0] >> 0,
%                 Ix.T @ (Q2[0] - Q2[-1]) @ Ix >> 0]
% 
% # Wc e Wd (blocos PSD)
% constraints += [cp.bmat([[Wc1, Jc.T],
%                          [Jc,  Q1[-1]]]) >> 0]
% constraints += [cp.bmat([[Wc2, Jc.T],
%                          [Jc,  Q2[-1]]]) >> 0]
% constraints += [cp.bmat([[Wd1, Jd.T],
%                          [Jd,  Q1[0]]]) >> 0]
% constraints += [cp.bmat([[Wd2, Jd.T],
%                          [Jd,  Q2[0]]]) >> 0]
% 
% # Objetivo (mesmo formato do MATLAB: pi_(1)(Wc1+Wd1)+pi_(2)(Wc2+Wd2))
% obj = pi_[0] * (Wc1 + Wd1) + pi_[1] * (Wc2 + Wd2)
% 
% prob = cp.Problem(cp.Minimize(obj), constraints)
% 
% # Você pode escolher o solver disponível no seu ambiente:
% # opções comuns: "MOSEK", "GUROBI", "CPLEX", "SCS", "CVXOPT"
% # Aqui tentamos automaticamente:
% 
% # Solver (equivalente ao SeDuMi; SCS é padrão confiável para SDP)
% eps = 1e-3
% ##gopt2 = prob.solve(
% ##          solver=cp.SCS,
% ##          eps=1e-7,
% ##          max_iters=10_000,
% ##          alpha=1.7,
% ##          use_indirect=False,
% ##          acceleration_lookback=10,
% ##          acceleration_interval=10,
% ##          warm_start=True,
% ##          verbose=False
% ##    )
% 
% gopt2 = prob.solve(
%           solver=cp.CVXOPT,
%           max_iters=100,       # mais iterações
%           abstol=eps,          # tolerâncias mais apertadas
%           reltol=eps,
%           feastol=eps,
%           refinement=3,        # mais passos de refinamento
%           verbose=True
%       )
% 
% 
% print("gopt2 (valor objetivo) =", gopt2)
% 
% Q10 = Q1[0].value
% Q20 = Q2[0].value
% 
% # Extrai ganhos L1, L2 (como no MATLAB)
% # P = inv(Q);  P = [[Pxx, Pxu],[Pux, Puu]] com dims (nx,nu)
% def extract_L_from_Q(Q):
%     P = np.linalg.inv(Q)
%     V = P[0:nx, nx:nx+nu]            # V10
%     Xh = P[nx:nx+nu, nx:nx+nu]       # Xh10
%     L = -np.linalg.solve(Xh, V.T).T  # L = - Xh^{-1} V^T (ajuste de dims)
%     return L
% 
% L1 = extract_L_from_Q(Q10)
% L2 = extract_L_from_Q(Q20)
% La = np.vstack((L1.flatten(), L2.flatten()))
% print("L1:", L1.flatten())
% print("L2:", L2.flatten())
% print("La:\n", La)
% 
% # -----------------------------
% # Simulação (ode45 -> solve_ivp)
% # -----------------------------
% trials = 100
% tk = np.arange(0.0, 25.0 + h, h)  # 0:h:25
% Z_list = []
% Uk_list = []
% 
% for n in range(trials):
%     xt_block = []
%     xk = np.zeros((nx, len(tk)+1))
%     xk[:, [0]] = x0
%     uk = np.zeros(len(tk))
%     t_full = []
% 
%     for k in range(len(tk)):
%         # tempo de subpasso: h*(k-1):h/np:h*k  -> aqui k inicia 0; ajustamos intervalos
%         t0 = h * k
%         t1 = h * (k + 1)
%         t_eval = np.linspace(t0, t1, np_steps + 1)
% 
%         # "Markov" (mesma lógica do seu if rand > pi_(1))
%         if np.random.rand() > pi_[0]:
%             L = La[0, :]  # modo 1
%             At = A_list[0]
%             Bt = B_list[0]
%         else:
%             L = La[1, :]  # modo 2
%             At = A_list[1]
%             Bt = B_list[1]
% 
%         # wc/wd impulsivos no primeiro passo
%         wc = 1.0 if (k == 0) else 0.0
%         wd = 1.0 if (k == 0) else 0.0
% 
%         uk[k] = float(L @ xk[:, [k]] + Eu * wd)
% 
%         def f_ode(t, x):
%             x = x.reshape(-1, 1)
%             dx = At @ x + Bt * uk[k] + E * wc
%             return dx.flatten()
% 
%         sol = solve_ivp(f_ode, (t0, t1), xk[:, k], t_eval=t_eval, vectorized=False)
%         t_full.append(sol.t)
%         xt_block.append(sol.y.T)
%         xk[:, [k+1]] = sol.y[:, [-1]]
% 
%     # concatena blocos
%     t = np.concatenate(t_full)
%     xt = np.vstack(xt_block)
%     z = (Cz @ xt.T).flatten()
% 
%     Z_list.append(z)
%     Uk_list.append(uk)
% 
% # -----------------------------
% # Plots (sem escolher cores)
% # -----------------------------
% plt.figure(1, figsize=(8, 6))
% 
% # z(t)
% plt.subplot(2,1,1)
% for z in Z_list:
%     plt.plot(t, np.abs(z**2), linewidth=0.5, linestyle='-.')
% # destaca a última simulação:
% plt.plot(t, np.abs(Z_list[-1]**2), linewidth=2.0)
% plt.grid(True)
% plt.ylabel('z(t)')
% plt.xlabel('t')
% plt.axis([0, 25, -2, 2])
% 
% # u[k]
% plt.subplot(2,1,2)
% plt.step(tk, Uk_list[-1], where='post', linewidth=2.0)
% plt.grid(True)
% plt.ylabel('u[k]')
% plt.xlabel('t(h)')
% plt.axis([0, tk[-1], -4, 4])
% 
% plt.tight_layout()
% plt.show()
% 
% % Segunda Parte de Python
% 
% # -- coding: utf-8 --
% # Example 6.2 (Geromel) — versão Python + CVXPY
% 
% import numpy as np
% import cvxpy as cp
% 
% # -----------------------------
% # Dados
% # -----------------------------
% A1 = np.array([[0, 1, 0],
%                [0, 0, 1],
%                [1, -5, -9]], dtype=float)
% E1 = np.array([[0], [0], [1]], dtype=float)
% 
% A2 = np.array([[0, 1, 0],
%                [0, 0, 1],
%                [0, -5, -9]], dtype=float)
% E2 = np.array([[0], [0], [2]], dtype=float)
% 
% Cy1 = np.array([[1, 0, 0]], dtype=float)
% Cy2 = np.array([[0, 0, 1]], dtype=float)
% Ey1 = 5.0
% Ey2 = 1.0
% 
% Cz  = np.array([[0, 1, 0]], dtype=float)
% 
% h  = 1.5
% np_steps = 64
% eta = h/np_steps
% 
% nz, nx = Cz.shape            # nz=1, nx=3
% ny = Cy1.shape[0]            # ny=1
% 
% Lamb = np.array([[-1,  1],
%                  [ 2, -2]], dtype=float)
% pi0 = np.array([0.75, 0.25], dtype=float)
% 
% # -----------------------------
% # Variáveis (CVXPY)
% # -----------------------------
% # Wd como 1x1 (evita problemas de concatenação no bmat)
% Wd1 = cp.Variable((1,1), PSD=True)
% Wd2 = cp.Variable((1,1), PSD=True)
% 
% Kd1 = cp.Variable((nx, ny))           # nx x ny
% Kd2 = cp.Variable((nx, ny))           # nx x ny
% 
% # X1[p], X2[p] simétricas para p=0..np_steps (equivalente a 1..np+1 no MATLAB)
% X1 = [cp.Variable((nx, nx), symmetric=True) for _ in range(np_steps + 1)]
% X2 = [cp.Variable((nx, nx), symmetric=True) for _ in range(np_steps + 1)]
% 
% constraints = []
% 
% # -----------------------------
% # eq. (6.60): para p = 0..np_steps-1
% # -----------------------------
% I_nz = np.eye(nz)
% 
% for p in range(np_steps):
%     dX1 = (X1[p+1] - X1[p]) / eta
%     dX2 = (X2[p+1] - X2[p]) / eta
% 
%     # ---- modo 1 (A1)
%     T1_p  = dX1 + A1.T @ X1[p]  + (A1.T @ X1[p]).T  + Lamb[0,0]*X1[p]  + Lamb[0,1]*X2[p]
%     T1_p1 = dX1 + A1.T @ X1[p+1]+ (A1.T @ X1[p+1]).T+ Lamb[0,0]*X1[p+1]+ Lamb[0,1]*X2[p+1]
% 
%     blk_660_1 = cp.bmat([[T1_p,    Cz.T],
%                          [Cz,     -I_nz]])
%     blk_660_2 = cp.bmat([[T1_p1,   Cz.T],
%                          [Cz,     -I_nz]])
% 
%     constraints += [blk_660_1 << 0, blk_660_2 << 0]
% 
%     # ---- modo 2 (A2)
%     T2_p  = dX2 + A2.T @ X2[p]  + (A2.T @ X2[p]).T  + Lamb[1,0]*X1[p]  + Lamb[1,2-1]*X2[p]
%     T2_p1 = dX2 + A2.T @ X2[p+1]+ (A2.T @ X2[p+1]).T+ Lamb[1,0]*X1[p+1]+ Lamb[1,2-1]*X2[p+1]
% 
%     blk_660_3 = cp.bmat([[T2_p,    Cz.T],
%                          [Cz,     -I_nz]])
%     blk_660_4 = cp.bmat([[T2_p1,   Cz.T],
%                          [Cz,     -I_nz]])
% 
%     constraints += [blk_660_3 << 0, blk_660_4 << 0]
% 
% # -----------------------------
% # eq. (6.61): saltos nas bordas (>= 0)
% # [X_end, X1 + Cy1'Kd1'; (.)', X1]  e idem para X2/Kd2
% # -----------------------------
% blk_661_1 = cp.bmat([[X1[-1],                   X1[0] + Cy1.T @ Kd1.T],
%                      [(X1[0] + Cy1.T @ Kd1.T).T,            X1[0]]])
% blk_661_2 = cp.bmat([[X2[-1],                   X2[0] + Cy2.T @ Kd2.T],
%                      [(X2[0] + Cy2.T @ Kd2.T).T,            X2[0]]])
% 
% constraints += [blk_661_1 >> 0, blk_661_2 >> 0]
% 
% # -----------------------------
% # Wd (>= 0)
% # [Wd1, (Kd1*Ey1)'; (Kd1*Ey1), X1[0]]
% # [Wd2, (Kd2*Ey2)'; (Kd2*Ey2), X2[0]]
% # -----------------------------
% Kd1Ey1 = Kd1 * Ey1                  # nx x 1
% Kd2Ey2 = Kd2 * Ey2                  # nx x 1
% 
% blk_wd1 = cp.bmat([[Wd1, (Kd1Ey1).T],
%                    [Kd1Ey1,  X1[0]]])
% blk_wd2 = cp.bmat([[Wd2, (Kd2Ey2).T],
%                    [Kd2Ey2,  X2[0]]])
% 
% constraints += [blk_wd1 >> 0, blk_wd2 >> 0]
% 
% # -----------------------------
% # Objetivo
% # obj = pi0(1)*(trace(E1'*X1{end}*E1)+trace(Wd1)) + ...
% # -----------------------------
% E1_vec = E1.reshape(-1)            # (nx,)
% E2_vec = E2.reshape(-1)            # (nx,)
% 
% term1 = cp.quad_form(E1_vec, X1[-1]) + cp.trace(Wd1)  # escalar
% term2 = cp.quad_form(E2_vec, X2[-1]) + cp.trace(Wd2)
% 
% obj = pi0[0]*term1 + pi0[1]*term2
% 
% prob = cp.Problem(cp.Minimize(obj), constraints)
% 
% # Solver (equivalente ao SeDuMi; SCS é padrão confiável para SDP)
% eps = 1e-3
% ##gopt2 = prob.solve(
% ##          solver=cp.SCS,
% ##          eps=1e-7,
% ##          max_iters=10_000,
% ##          alpha=1.7,
% ##          use_indirect=False,
% ##          acceleration_lookback=10,
% ##          acceleration_interval=10,
% ##          warm_start=True,
% ##          verbose=False
% ##    )
% 
% gopt2 = prob.solve(
%           solver=cp.CVXOPT,
%           max_iters=100,       # mais iterações
%           abstol=eps,          # tolerâncias mais apertadas
%           reltol=eps,
%           feastol=eps,
%           refinement=3,        # mais passos de refinamento
%           verbose=True
%       )
% 
% 
% print("gopt2 (valor objetivo) =", gopt2)
% 
% # -----------------------------
% # Extração de soluções
% # -----------------------------
% X10 = X1[0].value
% X20 = X2[0].value
% Kd1_val = Kd1.value
% Kd2_val = Kd2.value
% 
% # Bd1 = -X10\Kd1  (solução de sistema linear)
% Bd1 = -np.linalg.solve(X10, Kd1_val)
% Bd2 = -np.linalg.solve(X20, Kd2_val)
% Bd  = np.hstack((Bd1, Bd2))
% 
% print("Bd1:\n", Bd1)
% print("Bd2:\n", Bd2)
% print("Bd:\n", Bd)

%% Simulação

%% Simulação Monte Carlo e gráficos do MJLS

% %% Simulação correta - Exemplo 6.1
% 
% trials = 100;
% Tfinal = 15;
% tk = 0:h:Tfinal;
% 
% x0 = [0; 0; 1];
% 
% % Matriz de probabilidade de transição para passo h
% Pmarkov = expm(Lamb*h);
% 
% figure
% subplot(2,1,1)
% hold on; grid on
% xlabel('t')
% ylabel('||z(t)||^2')
% 
% subplot(2,1,2)
% hold on; grid on
% xlabel('t')
% ylabel('x_1 , x_2')
% 
% for n = 1:trials
% 
%     xk = x0;
%     modo = 1;
% 
%     xtotal = [];
%     ttotal = [];
%     x1save = [];
%     x2save = [];
% 
%     for k = 1:length(tk)-1
% 
%         % Seleção das matrizes conforme o modo atual
%         if modo == 1
%             At = A1;
%             Bt = B1;
%             whos L1;
%             whos L2
%             L  = L1;
%         else
%             At = A{2};
%             Bt = B{2};
%             L  = L2;
%         end
% 
%         % Impulsos iniciais
%         if k == 1
%             wc = 1;
%             wd = 1;
%         else
%             wc = 0;
%             wd = 0;
%         end
% 
%         % Controle amostrado
%         uk = L*xk + Eu*wd;
% 
%         % Simulação dentro do intervalo [tk, tk+h]
%         time = tk(k):h/np:tk(k+1);
% 
%         [T,X] = ode45(@(t,x) At*x + Bt*uk + E*wc, time, xk);
% 
%         xtotal = [xtotal; X];
%         ttotal = [ttotal; T];
% 
%         xk = X(end,:)';
% 
%         % Atualização Markoviana
%         r = rand;
%         if modo == 1
%             if r <= Pmarkov(1,1)
%                 modo = 1;
%             else
%                 modo = 2;
%             end
%         else
%             if r <= Pmarkov(2,1)
%                 modo = 1;
%             else
%                 modo = 2;
%             end
%         end
%     end
% 
%     z = Cz*xtotal';
% 
%     subplot(2,1,1)
%     plot(ttotal, abs(z).^2, 'r:', 'LineWidth', 0.5)
% 
%     subplot(2,1,2)
%     plot(ttotal, xtotal(:,1), 'r:', 'LineWidth', 0.5)
%     plot(ttotal, xtotal(:,2), 'b:', 'LineWidth', 0.5)
% 
% end
% 
% % Última trajetória destacada
% subplot(2,1,1)
% plot(ttotal, abs(z).^2, 'b', 'LineWidth', 2)
% axis([0 Tfinal 0 inf])
% 
% subplot(2,1,2)
% plot(ttotal, xtotal(:,1), 'r', 'LineWidth', 2)
% plot(ttotal, xtotal(:,2), 'b--', 'LineWidth', 2)
% axis([0 Tfinal -20 40])