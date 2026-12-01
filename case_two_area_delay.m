function results = case_two_area_delay
%CASE_TWO_AREA_DELAY Reproducible illustrative power-system DDAE case.
% Run from the repository root: results = case_two_area_delay;
% Base MATLAB only. No Control/Optimization/Symbolic Toolbox required.
% Illustrative aggregate parameters; NOT the Kundur benchmark.
% Speeds are electrical rad/s, angle is rad, powers are pu.
out = fullfile(fileparts(mfilename('fullpath')), 'case_results');
fprintf('Starting two-area descriptor-delay case.\n');
if ~exist(out,'dir'), mkdir(out); end
M1=0.035; M2=0.050; D1=0.010; D2=0.015;
K=0.8; g1=0.012; g2=0.008; tau=0.15;
T=diag([1 M1 M2 0]);
J0=[0 1 -1 0;0 -D1 0 -1;0 0 -D2 1;K 0 0 -1];
J1=[0 0 0 0;0 -g1 g1 0;0 g2 -g2 0;0 0 0 0];
B=[0 0;1 0;0 1;0 0];
C=[0 1 0 0;0 0 1 0;0 0 0 1];
% Exact elimination of P=K*delta gives a retarded 3-state DDE.
E=[eye(3);K 0 0];
A0=T(1:3,1:3)\(J0(1:3,:)*E);
A1=T(1:3,1:3)\(J1(1:3,:)*E);
Br=T(1:3,1:3)\B(1:3,:);
Delta=@(s) s*T-J0-J1*exp(-s*tau);
% Multistart determinant Newton search, checked by contour root count.
box=[-40 1 -100 100]; rootsFound=[];
for re=-40:4:0
    for im=-100:2:100
        z=re+1i*im;
        for it=1:80
            f=det(Delta(z)); h=1e-5;
            df=(det(Delta(z+h))-det(Delta(z-h)))/(2*h);
            if ~isfinite(f) || abs(df)<1e-14, break; end
            step=f/df;
            if abs(step)>10, step=10*step/abs(step); end
            z=z-step;
            if abs(step)<1e-11, break; end
        end
        if real(z)>box(1) && real(z)<box(2) && imag(z)>box(3) && imag(z)<box(4) ...
                && min(svd(Delta(z)))/max(1,norm(Delta(z),2))<1e-10
            if isempty(rootsFound) || min(abs(rootsFound-z))>1e-6
                rootsFound(end+1,1)=z; %#ok<AGROW>
            end
        end
    end
end
[~,ix]=sort(imag(rootsFound)); rootsFound=rootsFound(ix);
counts=[contour_count(Delta,box,2000),contour_count(Delta,box,4000)];
assert(all(counts==numel(rootsFound)), 'Root count/search mismatch');
fprintf('Found and contour-checked %d roots in the search rectangle.\n',numel(rootsFound));
% Select a conjugate pair in the engineering band 0.5--1.5 Hz.
selected=rootsFound(abs(imag(rootsFound))/(2*pi)>=0.5 & ...
    abs(imag(rootsFound))/(2*pi)<=1.5);
assert(numel(selected)==2,'Expected one target pair');
lambda=selected(imag(selected)>0);
[U,S,V]=svd(Delta(lambda)); v=V(:,end);
[~,j]=max(abs(v)); v=v*exp(-1i*angle(v(j)));
w=U(:,end); Dprime=T+tau*J1*exp(-lambda*tau);
N=w'*Dprime*v; w=w/conj(N); % v'*v=1 and w'*Dprime*v=1.
assert(S(end-1,end-1)>1e-6 && abs(N)>1e-6,'Degenerate root');
rightResidual=norm(Delta(lambda)*v)/(norm(Delta(lambda))*norm(v));
leftResidual=norm(w'*Delta(lambda))/(norm(Delta(lambda))*norm(w));
xi=linspace(-tau,0,601); modes=[v conj(v)]; ls=[lambda conj(lambda)];
ws=[w conj(w)]; pairing=zeros(2);
for a=1:2
    for b=1:2
        pairing(a,b)=ws(:,a)'*T*modes(:,b)+trapz(xi, ...
          exp(-ls(a)*(xi+tau)+ls(b)*xi))*(ws(:,a)'*J1*modes(:,b));
    end
end
t=0:0.01:10; history=[0.01;0;0];
input=@(s) [0.003*exp(-((s-1)/0.25).^2);zeros(size(s))];
opts=ddeset('RelTol',1e-10,'AbsTol',1e-12,'MaxStep',0.01);
sol=dde23(@(s,q,qd) A0*q+A1*qd+Br*input(s),tau,history,[0 t(end)],opts);
fprintf('Full DDE integrated; evaluating history projections.\n');
X=E*deval(sol,t); Y=C*X;
z=project(sol,t,history,E,T,J1,tau,lambda,w,601);
zCoarse=project(sol,t,history,E,T,J1,tau,lambda,w,301);
modal=ode45(@(s,a) lambda*a+w'*B*input(s),[0 t(end)],z(1), ...
    odeset('RelTol',1e-11,'AbsTol',1e-13,'MaxStep',0.01));
zRef=deval(modal,t);
naive=w'*T*X; % Omitting the history term is the comparison, not the method.
Yhat=2*real((C*v)*z);
modalError=norm(z-zRef)/norm(zRef);
naiveError=norm(naive-zRef)/norm(zRef);
quadratureChange=norm(z-zCoarse)/norm(z);
outputError=sqrt(trapz(t,(Y-Yhat).^2,2)./trapz(t,Y.^2,2));
algebraicError=max(abs(X(4,:)-K*X(1,:)));
fprintf('Projection relative error: %.3e; boundary-only: %.3e.\n',modalError,naiveError);
% Input-channel comparison: identical pulses and zero initial history.
channelPeak=zeros(2,1); channelPrediction=zeros(2,1);
for j=1:2
    bj=Br(:,j);
    sj=dde23(@(s,q,qd) A0*q+A1*qd+bj*0.003*exp(-((s-1)/0.25).^2), ...
        tau,zeros(3,1),[0 t(end)],opts);
    zj=project(sj,t,zeros(3,1),E,T,J1,tau,lambda,w,601);
    channelPeak(j)=max(abs(zj));
    mj=ode45(@(s,a) lambda*a+(w'*B(:,j))*0.003*exp(-((s-1)/0.25).^2), ...
        [0 t(end)],0,odeset('RelTol',1e-11,'AbsTol',1e-13));
    channelPrediction(j)=max(abs(deval(mj,t)));
    fprintf('Input channel %d validated.\n',j);
end
% Same modal coordinate, speed outputs with identical units.
control=abs(w'*B).'; observe=abs(C*v);
% A pure target-mode history independently verifies output coefficients.
modeHistory=@(s) 0.01*2*real(v(1:3)*exp(lambda*s));
sm=dde23(@(s,q,qd) A0*q+A1*qd,tau,modeHistory,[0 t(end)],opts);
Ym=C*E*deval(sm,t);
YmExact=0.01*2*real((C*v)*exp(lambda*t));
pureModeOutputError=norm(Ym-YmExact,'fro')/norm(YmExact,'fro');
% Fit each real output to the same modal sine/cosine basis.
basis=[real(exp(lambda*t));imag(exp(lambda*t))];
coeff=Ym(1:2,:)/basis;
fittedSpeedRatio=norm(coeff(1,:))/norm(coeff(2,:));
results=struct('lambda',lambda,'frequencyHz',imag(lambda)/(2*pi), ...
 'dampingRatio',-real(lambda)/abs(lambda),'roots',rootsFound, ...
 'rootCounts',counts,'rightResidual',rightResidual,'leftResidual',leftResidual, ...
 'normalization',w'*Dprime*v,'pairingError',norm(pairing-eye(2),'fro'), ...
 'modalError',modalError,'naiveError',naiveError,'quadratureChange',quadratureChange, ...
 'outputRelativeErrors',outputError,'algebraicError',algebraicError, ...
 'controllability',control,'observability',observe,'inputPeak',channelPeak, ...
 'inputPeakPrediction',channelPrediction,'speedAmplitudeRatio',observe(1)/observe(2), ...
 'pureModeOutputError',pureModeOutputError,'fittedSpeedRatio',fittedSpeedRatio);
assert(modalError<1e-4 && quadratureChange<1e-4,'Projection validation failed');
save(fullfile(out,'results.mat'),'results','T','J0','J1','B','C','tau', ...
    'v','w','t','X','Y','Yhat','z','zRef','naive','pairing','Ym','YmExact','-v7');
metrics=results; metrics.lambda=[real(lambda) imag(lambda)];
metrics.roots=[real(rootsFound) imag(rootsFound)];
metrics.normalization=[real(results.normalization) imag(results.normalization)];
fid=fopen(fullfile(out,'metrics.json'),'w'); fprintf(fid,'%s',jsonencode(metrics)); fclose(fid);
writetable(table(real(rootsFound),imag(rootsFound),abs(imag(rootsFound))/(2*pi), ...
    'VariableNames',{'Real','Imag','FrequencyHz'}),fullfile(out,'roots.csv'));
writetable(table((1:2)',control,channelPeak,channelPrediction, ...
    'VariableNames',{'Input','Coupling','ProjectedPeak','PredictedPeak'}),fullfile(out,'input_channels.csv'));
writetable(array2table([t' Y' Yhat'],'VariableNames',{'Time','omega1','omega2','P', ...
    'omega1_reconstructed','omega2_reconstructed','P_reconstructed'}),fullfile(out,'responses.csv'));
if ~usejava('jvm')
    fprintf('Numerical validation complete. No JVM: run make_letter_figures.py for publication figures.\n');
    disp(results); return;
end
set(groot,'defaultAxesFontSize',11,'defaultLineLineWidth',1.3);
f=figure('Visible','off','Color','w','Position',[50 50 1050 730]);
subplot(2,2,1); plot(real(rootsFound),imag(rootsFound)/(2*pi),'ko'); hold on;
plot(real(selected),imag(selected)/(2*pi),'rx','MarkerSize',10); grid on;
xlabel('Real part (s^{-1})'); ylabel('Frequency (Hz)'); title('Finite roots in search rectangle');
subplot(2,2,2); plot(t,real(zRef),'k-',t,real(z),'r--',t,real(naive),'b:'); grid on;
xlabel('Time (s)'); ylabel('Re(z_k)'); legend('Scalar modal equation','History pairing','Boundary only');
subplot(2,2,3); plot(t,Y(3,:),'k-',t,Yhat(3,:),'r--'); grid on;
xlabel('Time (s)'); ylabel('Tie-line power (pu)'); legend('Simulation results','Selected pair');
subplot(2,2,4); plot(t,Y(3,:)-Yhat(3,:)); grid on;
xlabel('Time (s)'); ylabel('Output residual (pu)'); title('No residual decay assumption');
exportgraphics(f,fullfile(out,'modal_validation.png'),'Resolution',200);
exportgraphics(f,fullfile(out,'modal_validation.pdf'),'ContentType','vector'); close(f);
f=figure('Visible','off','Color','w','Position',[50 50 900 350]);
subplot(1,2,1); bar([channelPeak channelPrediction]); grid on;
xticklabels({'Area 1 input','Area 2 input'}); ylabel('Peak |z_k|'); legend('History projection','Modal prediction');
subplot(1,2,2); bar(observe(1:2)); grid on; xticklabels({'omega_1','omega_2'});
ylabel('|C_l v_k| (speed channels)'); title('Same modal coordinate and units');
exportgraphics(f,fullfile(out,'channel_validation.png'),'Resolution',200); close(f);
disp(results);
end

function z=project(sol,t,hist,E,T,J1,tau,lambda,w,nq)
xi=linspace(-tau,0,nq)'; times=xi+t;
% Repeated history queries share a uniform mesh. Evaluate unique times
% once, rather than asking deval to interpolate >10^6 repeated points.
[queries,~,lookup]=unique(round(times(:),12));
qu=repmat(hist,1,numel(queries)); pos=queries>0;
qu(:,pos)=deval(sol,queries(pos)); q=qu(:,lookup);
weighted=reshape((w'*J1*E)*q,nq,numel(t));
z=w'*T*E*deval(sol,t)+trapz(xi,exp(-lambda*(xi+tau)).*weighted,1);
end

function count=contour_count(Delta,b,n)
% Argument principle for entire det Delta, no poles in the rectangle.
z=[linspace(b(1)+1i*b(3),b(2)+1i*b(3),n), ...
   linspace(b(2)+1i*b(3),b(2)+1i*b(4),n), ...
   linspace(b(2)+1i*b(4),b(1)+1i*b(4),n), ...
   linspace(b(1)+1i*b(4),b(1)+1i*b(3),n)];
f=arrayfun(@(s) det(Delta(s)),z);
assert(all(abs(f)>1e-10),'Contour too close to root');
count=round(sum(angle(f(2:end)./f(1:end-1)))/(2*pi));
end
