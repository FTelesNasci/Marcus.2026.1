close all, clear all, clc

%% Artigo Pradhan 2015 - Example 2

A=[ -0.764  0.387 -12.9 0 0.952  6.05;
     0.024 -0.174  4.31 0 -1.76 -0.416;
     0.006 -0.999 -0.0578 0.0369 0.0092 -0.0012;
     1 0 0 0 0 0;
     0 0 0 0 -10 0;
     0 0 0 0 0 -5];

B=[0 0 0 0 20 0;
   0 0 0 0 0 10]';

C=[0 0 1 0 0 0;
   0 0 0 1 0 0];

D=zeros(2);

[n,p]=size(B);

S=[C zeros(p);
   C*A zeros(p);
   zeros(p,n) eye(p)];

Qc=diag([1 1 1e5 1e5 1 1 1e6 1e6]);
Rc=eye(2);

z0=[0 0 0 0 0 0 1 1]';

Ah=[A zeros(size(B));
   -C zeros(size(D))];

Bh=[B;
    zeros(size(D))];

delta=0.6;

Delta1=diag([1+delta 1+delta]);
Delta2=diag([1-delta 1-delta]);

%% Ganho LQR benchmark

[Klqr,Plqr]=lqr(Ah,Bh,Qc,Rc);
J=z0'*Plqr*z0

%% Otimizacao LMI - modelo proposto

gamma=16e5;

opts=sdpsettings;
opts.solver='lmilab';
opts.tol=1e-2;
opts.lmilab.maxiter=100;
opts.verbose=1;

[m,nc]=size(Bh);

P=sdpvar(m,m,'symmetric');
Y=sdpvar(nc,m,'full');

X=[S*P; Y];
[mx,nx]=size(X);

W=sdpvar(mx,mx,'symmetric');
Z=sdpvar(nx,nx,'symmetric');

LMIs=[];

LMIs=[LMIs, P>=0];

FI=(Ah*P+Bh*Y)+(Ah*P+Bh*Y)';

Riccati=[FI     P          Y';
         P  -inv(Qc)  zeros(m,nc);
         Y zeros(nc,m)  -inv(Rc)] <= 0;

Restr5=[gamma z0';
        z0    P] >= 0;

Restr8=[W X;
        X' Z] >= 0;

LMIs=[LMIs,Riccati,Restr5,Restr8];

obj=trace(W)+trace(Z);

optimize(LMIs,obj,opts)

P=value(P);
Y=value(Y);

K=Y/P;

%% Ganhos PID aproximados pelo metodo do artigo

Kpdi=K*pinv(S);

K_p=Kpdi(:,1:2);
K_d=Kpdi(:,3:4);
K_i=Kpdi(:,5:6);

Kd=K_d*(eye(2)+C*B*K_d);
Kp=(eye(2)-Kd*C*B)*K_p;
Ki=(eye(2)-Kd*C*B)*K_i;

Kpid=inv(eye(2)-Kd*C*B)*[Kp Kd Ki]*S;

disp('Ganho benchmark K')
K

disp('Ganho proposto Kpid')
Kpid

%% Implementacao dos saltos markovianos

Lamb=[-2 2;
       1 -1];

pi0=[0.25 0.75];

Tfinal=20;
dt=0.005;
t=0:dt:Tfinal;
Nt=length(t);

nsim=100;

ref_fun=@(tt) [1;0]*(tt<Tfinal/2) + [1;2]*(tt>=Tfinal/2);

Bcl=[zeros(6,2);
     eye(2)];

Ccl=[C zeros(2)];

% Modos markovianos
Kbench{1}=Delta1*K;
Kbench{2}=Delta2*K;

Kprop{1}=Delta1*Kpid;
Kprop{2}=Delta2*Kpid;

disp('Ganhos benchmark com saltos markovianos')
Kbench_mode1=Kbench{1}
Kbench_mode2=Kbench{2}

disp('Ganhos propostos com saltos markovianos')
Kprop_mode1=Kprop{1}
Kprop_mode2=Kprop{2}

for i=1:2
    Abench{i}=Ah+Bh*Kbench{i};
    Aprop{i}=Ah+Bh*Kprop{i};
end

Ybench_all=zeros(Nt,2,nsim);
Yprop_all=zeros(Nt,2,nsim);

METbench=zeros(nsim,4);
METprop=zeros(nsim,4);

for s=1:nsim

    if rand <= pi0(1)
        modo=1;
    else
        modo=2;
    end

    xb=zeros(8,1);
    xp=zeros(8,1);

    nextJump=-log(rand)/(-Lamb(modo,modo));

    yb=zeros(Nt,2);
    yp=zeros(Nt,2);
    rr=zeros(Nt,2);

    tempo=0;

    for k=1:Nt

        tk=t(k);

        yb(k,:)=(Ccl*xb)';
        yp(k,:)=(Ccl*xp)';
        rr(k,:)=ref_fun(tk)';

        if k==Nt
            break
        end

        tf=t(k+1);

        while tempo < tf - 1e-12

            tau=min(tf,nextJump);
            hstep=tau-tempo;

            r=ref_fun(tempo);

            Mb=[Abench{modo} Bcl*r;
                zeros(1,8) 0];

            Mp=[Aprop{modo} Bcl*r;
                zeros(1,8) 0];

            auxb=expm(Mb*hstep)*[xb;1];
            auxp=expm(Mp*hstep)*[xp;1];

            xb=auxb(1:8);
            xp=auxp(1:8);

            tempo=tau;

            if abs(tempo-nextJump)<1e-10
                modo=3-modo;
                nextJump=tempo-log(rand)/(-Lamb(modo,modo));
            end
        end
    end

    Ybench_all(:,:,s)=yb;
    Yprop_all(:,:,s)=yp;

    METbench(s,:)=desempenho_indices(t,rr,yb);
    METprop(s,:)=desempenho_indices(t,rr,yp);
end

%% Resultados medios de Monte Carlo

Ybench_mean=mean(Ybench_all,3);
Yprop_mean=mean(Yprop_all,3);

Metricas_benchmark=array2table(mean(METbench,1), ...
    'VariableNames',{'ISE','ITSE','ITAE','TV'});

Metricas_proposto=array2table(mean(METprop,1), ...
    'VariableNames',{'ISE','ITSE','ITAE','TV'});

disp('Indices medios - benchmark')
disp(Metricas_benchmark)

disp('Indices medios - modelo proposto')
disp(Metricas_proposto)

Reducao_percentual=100*(mean(METbench,1)-mean(METprop,1))./mean(METbench,1);

Reducao_percentual=array2table(Reducao_percentual, ...
    'VariableNames',{'ISE','ITSE','ITAE','TV'});

disp('Reducao percentual do modelo proposto em relacao ao benchmark')
disp(Reducao_percentual)

%% Graficos y(t) medios

figure('Color','w')

subplot(2,1,1)
plot(t,Ybench_mean(:,1),'r','LineWidth',2)
hold on
plot(t,Yprop_mean(:,1),'b--','LineWidth',2)
plot(t,rr(:,1),'k:','LineWidth',1.5)
grid on
xlabel('Tempo (s)')
ylabel('y_1(t)')
legend('Benchmark','Proposto','Referencia','Location','best')
title('Comparacao da saida y_1(t)')

subplot(2,1,2)
plot(t,Ybench_mean(:,2),'r','LineWidth',2)
hold on
plot(t,Yprop_mean(:,2),'b--','LineWidth',2)
plot(t,rr(:,2),'k:','LineWidth',1.5)
grid on
xlabel('Tempo (s)')
ylabel('y_2(t)')
legend('Benchmark','Proposto','Referencia','Location','best')
title('Comparacao da saida y_2(t)')

%% Grafico de uma trajetoria amostral

idx=nsim;

figure('Color','w')

subplot(2,1,1)
plot(t,Ybench_all(:,1,idx),'r','LineWidth',1.8)
hold on
plot(t,Yprop_all(:,1,idx),'b--','LineWidth',1.8)
plot(t,rr(:,1),'k:','LineWidth',1.5)
grid on
xlabel('Tempo (s)')
ylabel('y_1(t)')
legend('Benchmark','Proposto','Referencia','Location','best')
title('Trajetoria amostral - y_1(t)')

subplot(2,1,2)
plot(t,Ybench_all(:,2,idx),'r','LineWidth',1.8)
hold on
plot(t,Yprop_all(:,2,idx),'b--','LineWidth',1.8)
plot(t,rr(:,2),'k:','LineWidth',1.5)
grid on
xlabel('Tempo (s)')
ylabel('y_2(t)')
legend('Benchmark','Proposto','Referencia','Location','best')
title('Trajetoria amostral - y_2(t)')

%% Funcao local para indices de desempenho

function met=desempenho_indices(t,r,y)

e=r-y;

e2=sum(e.^2,2);
ea=sum(abs(e),2);

ISE=trapz(t,e2);
ITSE=trapz(t,t(:).*e2);
ITAE=trapz(t,t(:).*ea);

TV=sum(sum(abs(diff(y,1,1))));

met=[ISE ITSE ITAE TV];

end

