%% 数据准备
clear
clc
%% 参数设置
f=5.3*1e9;c=3e8;
sigma1=0.06*0.01;sigma2=0.02*0.01;
L1=5*0.01;L2=3*0.01;
eps_r=64.21-37.52*j;
eps_ri=3.4-0.22*j;
eps_rw=eps_r;
d=0.5;fv=0.2;r=0.25*0.001;
k=2*pi/(c/f);
theta=linspace(pi/18,pi/18*7,50);
sigma0=zeros(2,length(theta));
PR_db=zeros(1,length(theta));
n=sqrt(eps_ri);
thetat=asin(sin(theta)/real(n));
psai=0;psais=pi;

%% 模拟
    for idx=1:length(theta)
        sigma0(1,idx)=sigma_0(theta(idx),theta(idx),thetat(idx),thetat(idx),psai,psais,sigma1,sigma2,d,r,fv,k,n,L1,L2,eps_r,eps_ri,'HH');
        sigma0(2,idx)=sigma_0(theta(idx),theta(idx),thetat(idx),thetat(idx),psai,psais,sigma1,sigma2,d,r,fv,k,n,L1,L2,eps_r,eps_ri,'VV');
        PR_db(idx)=PR(sigma0(2,idx),sigma0(1,idx));
    end
    plot(theta,PR_db);

%% 极化比
function res=PR(sigma_vv,sigma_hh)
res=10*log10(sigma_vv/sigma_hh);
end

%% 后向散射函数
function res=sigma_0(theta,thetas,theta0,thetat,psai,psais,sigma,sigmab,d,rs,fv,k,n,L1,L2,epss,epsb,polar_mode)
temp1=sigma_ts(theta,thetas,psai,psais,sigma,k,L1,polar_mode);
temp2=sigma_bs(theta,thetas,theta0,thetat,psai,psais,sigmab,d,rs,fv,k,L2,epss,epsb,polar_mode);
temp3=sigma_vol(theta,thetas,theta0,thetat,psai,psais,d,rs,fv,k,epss,epsb,polar_mode);
temp4=sigma_in(theta,thetas,theta0,thetat,psai,psais,sigmab,d,rs,fv,k,n,epss,epsb,polar_mode);
res=temp1+temp2+temp3+temp4;
end

function res=sigma_ts(theta,thetas,psai,psais,sigma,k,l,polar_mode)
res=0;
kz=k*cos(theta);ksz=k*cos(thetas);
kx=k*sin(theta)*cos(psai);ky=k*sin(theta)*sin(psai);
ksx=k*sin(thetas)*cos(psais);ksy=k*sin(thetas)*sin(psais);
k_reset=sqrt((ksx-kx)^2+(ksy-ky)^2);
sigmas=sqrt(2)*sigma/l;
for n=1:100
    res=res+(sigma^(2*n))*(abs(I_pp(theta,thetas,psai,psais,n,k,sigma,polar_mode))^2)*W(k_reset,l,n)/factorial(n);
end
temp=shadow_fun(theta,thetas,sigmas)*k*k/2*exp(-(sigma^2)*(kz^2+ksz^2));
res=res*temp;
end


function res=sigma_bs(theta,thetas,theta0,thetat,psai,psais,sigma,d,rs,fv,k,l,epss,epsb,polar_mode)
mu=cos(theta);mu_s=cos(thetas);
mu_0=cos(theta0);mu_t=cos(thetat);
temp1=mu_s*T(theta0,polar_mode)*exp(-k_e(rs,fv,k,epss,epsb)*d/mu_0)*sigma_ts(thetat,theta0,psai,psais,sigma,k,l,polar_mode);
temp2=exp(-k_e(rs,fv,k,epss,epsb)*d/mu_t)*T(theta,polar_mode)/mu_t;
res=temp1*temp2;
end

function res=sigma_vol(theta,thetas,theta0,thetat,psai,psais,d,rs,fv,k,epss,epsb,polar_mode)
mu=cos(theta);mu_s=cos(thetas);
mu_0=cos(theta0);mu_t=cos(thetat);
temp1=mu_s*T(theta0,polar_mode)*albedo(rs,fv,k,epss,epsb);
temp2=1-exp(-tao(rs,fv,k,epss,epsb,d)*(mu_0+mu_t)/(mu_0*mu_t));
if polar_mode=='VV'
    temp3=P_vv(mu_0,-mu_t,psai,psais)*mu_t*T(theta,polar_mode)/(mu_t+mu_0);
else
    temp3=P_hh(psai,psais)*mu_t*T(theta,polar_mode)/(mu_t+mu_0);
end
res=temp1*temp2*temp3;
end

% function res=sigma_in(theta,thetas,theta0,thetat,psai,psais,sigmab,d,rs,fv,k,n,epss,epsb,polar_mode)
% mu=cos(theta);mu_s=cos(thetas);
% mu_0=cos(theta0);mu_t=cos(thetat);
% k_l=k*real(n);
% temp1=mu_s*T(theta0,polar_mode)*albedo(rs,fv,k,epss,epsb)*T(theta,polar_mode)*exp(-(k_l^2)*(sigmab^2)*((mu_0+mu_t)^2));
% temp2=(exp(-k_e(rs,fv,k,epss,epsb)*d/mu_0)-exp(-k_e(rs,fv,k,epss,epsb)*d/mu_t))/(mu_0-mu_t);
% if polar_mode== 'VV'
%     temp3=mu_0*R_v(theta0)*P_vv(-mu_0,-mu_t,psai,psais)*exp(-k_e(rs,fv,k,epss,epsb)*d/mu_0);
%     temp4=mu_t*R_v(thetat)*P_vv(mu_0,mu_t,psai,psais)*exp(-k_e(rs,fv,k,epss,epsb)*d/mu_t);
% else
%     temp3=mu_0*R_h(theta0)*P_hh(psai,psais)*exp(-k_e(rs,fv,k,epss,epsb)*d/mu_0);
%     temp4=mu_t*R_h(thetat)*P_hh(psai,psais)*exp(-k_e(rs,fv,k,epss,epsb)*d/mu_t);
% end
% res=temp1*temp2*(temp3+temp4);
% end

function res=sigma_in(theta,thetas,theta0,thetat,psai,psais,sigmab,d,rs,fv,k,n,epss,epsb,polar_mode)
mu=cos(theta);mu_s=cos(thetas);
mu_0=cos(theta0);mu_t=cos(thetat);
k_l=k*real(n);
temp1=albedo(rs,fv,k,epss,epsb)*mu_s*(k_e(rs,fv,k,epss,epsb)*d/mu_t)*(T(theta,polar_mode)^2);
temp2=exp(-2*k_e(rs,fv,k,epss,epsb)*d/mu_t-4*(k_l^2)*(sigmab^2)*(mu_t^2));
if polar_mode=='VV'
    temp3=P_vv(-mu_t,-mu_t,psai,psais)+P_vv(mu_t,mu_t,psai,psais);
    temp4=R_v(thetat);
else
    temp3=P_hh(psai,psais)+P_hh(psai,psais);
    temp4=R_h(thetat);
end
res=temp1*temp2*temp3*temp4;
end

%% 瑞利交互项
function res=P_vv(mu_0,mu_t,psai,psais)
temp1=2*(1-mu_t^2)*(1-mu_0^2);
temp2=(mu_t^2)*(mu_0^2)*(1+cos(2*(psais-psai)));
temp3=4*mu_0*mu_t*sqrt((1-mu_t^2)*(1-mu_0^2))*cos(psais-psai);
res=0.75*(temp1+temp2+temp3);
end

function res=P_hh(psai,psais)
res=0.75*(1+cos(2*(psais-psai)));
end

%% 遮蔽函数
function res=shadow_fun(theta,thetas,sigmas)
res=1/(1+fun1(theta,sigmas)+fun1(thetas,sigmas));
end

function res=fun1(theta,sigmas)
res=0.5*(sqrt(2/pi)*sigmas/cot(theta)*exp(-cot(theta)^2/(2*sigmas^2))-erfc(cot(theta)/(sqrt(2)*sigmas)));
end

%% 表面相关函数
function res=W(k,l,n)
res=l*l*exp(-(k*l/4/n)^2)/(2*n);
end

%% 场系数函数
function res=I_pp(theta,thetas,psai,psais,n,k,sigma,polar_mode)
kz=k*cos(theta);ksz=k*cos(thetas);
temp1=((ksz+kz)^n)*f_pp(theta,thetas,psai,psais,polar_mode)*exp(-(sigma^2)*(kz*ksz));
temp2=(ksz^n*F(theta,thetas,psai,psais,polar_mode)+kz^n*F_s(theta,thetas,psai,psais,polar_mode))/2;
res=temp1+temp2;
end

function res=f_pp(theta,thetas,psai,psais,polar_mode)
res=(sin(theta)*sin(thetas)-(1+cos(theta)*cos(thetas))*cos(psais-psai))/(cos(theta)+cos(thetas));
if polar_mode=='VV'
    res=res*2*R_v(theta);
else
    res=res*-2*R_h(theta);
end
end

function res=T(theta,polar_mode)
mur=1;epsr=3.4;
if polar_mode=='VV'
    res=1-R_v(theta);
else
    res=2*cos(theta)/(cos(theta)+sqrt(mur*epsr-sin(theta)^2));
end
end

function res=R_v(theta)
epsr=3.4;mur=1;
temp1=epsr*cos(theta)-sqrt(epsr*mur-sin(theta)^2);
temp2=epsr*cos(theta)+sqrt(epsr*mur-sin(theta)^2);
res=temp1/temp2;
end

function res=R_h(theta)
epsr=3.4;mur=1;
temp1=mur*cos(theta)-sqrt(epsr*mur-sin(theta)^2);
temp2=mur*cos(theta)+sqrt(epsr*mur-sin(theta)^2);
res=temp1/temp2;
end

function res=F(theta,thetas,psai,psais,polar_mode)
epsr=3.4;mur=1;
temp2=sin(theta)*(sin(thetas)-sin(theta)*cos(psais-psai));
if polar_mode=='VV'
    temp1=(epsr*mur-sin(theta)^2-epsr*(cos(theta)^2))*(1+R_v(theta))^2;
    temp3=(epsr*cos(theta))^2*cos(thetas);
else
    temp1=-(epsr*mur-sin(theta)^2-mur*(cos(theta)^2))*(1+R_h(theta))^2;
    temp3=(mur*cos(theta))^2*cos(thetas);
end
res=temp1*temp2/temp3;
end

% function res=F_s(theta,thetas,psai,psais,polar_mode)
% epsr=3.4;mur=1;
% sq=sqrt(epsr*mur-sin(theta)^2);
% sq_s=sqrt(epsr*mur-sin(thetas)^2);
% rcs=(cos(thetas)/cos(theta))*(sq/sq_s);
% temp1=(1/rcs-1)*cos(thetas)*cos(psais-psai);
% temp2=(1-rcs)*(cos(psais-psai)-sin(theta)*sin(thetas))/cos(theta);
% if polar_mode=='VV'
%     temp3=(epsr-rcs)*sin(thetas)*(sin(theta)-sin(thetas)*cos(psais-psai))/sq;
%     res=(1-R_v(theta)^2)*(temp1+temp2+temp3);
% else
%     temp3=(mur-rcs)*sin(thetas)*(sin(theta)-sin(thetas)*cos(psais-psai))/sq;
%     res=-(1-R_h(theta)^2)*(temp1+temp2+temp3);
% end
% end

function res=F_s(theta,thetas,psai,psais,polar_mode)
epsr=3.4;mur=1;
sq=sqrt(epsr*mur-sin(theta)^2);
sq_s=sqrt(epsr*mur-sin(thetas)^2);
rcs=(cos(thetas)/cos(theta))*(sq/sq_s);
css=cos(thetas);
csf=cos(psais-psai);
c_1s=(csf-sin(theta)*sin(thetas))/(sq_s*cos(theta));
c_2s=sin(thetas)*(sin(theta)-sin(thetas)*csf)/cos(theta);
if polar_mode=='VV'
    T_v=1+R_v(theta);T_vm=1-R_v(theta);
    temp1=-(css*T_vm-sq_s*T_v/epsr);
    temp2=T_v*csf+T_vm*epsr*c_1s;
    temp3=(T_v^2-T_v*T_vm*css/sq_s)*c_2s;
    res=temp1*temp2+temp3;
else
    T_h=1+R_h(theta);T_hm=1-R_h(theta);
    temp1=(css*T_hm-sq_s*T_h);
    temp2=T_h*csf+T_hm*c_1s;
    temp3=(T_h^2-T_h*T_hm*css/sq_s)*c_2s;
    res=temp1*temp2-temp3;
end
end

%% 瑞利参数
function res=k_a(fv,k,epss,epsb)
% epss是散射体的相对介电常数
% epsb是环境的相对介电常数(这里是海冰)
eps_si=-imag(epss);
eps_br=real(epsb);
k_b=k*sqrt(epsb);
k_bi=-imag(k_b);k_br=real(k_b);
res=2*k_bi*(1-fv)+fv*k_br*eps_si/eps_br*(abs(3*epsb/(epss+2*epsb))^2);
end

function res=k_s(rs,fv,k,epss,epsb)
k_b=k*sqrt(epsb);
k_br=real(k_b);
N=3*fv/(4*pi*(rs^3));
res=8/3*pi*N*(k_br^4)*(rs^6)*(abs((epss-epsb)/(epss+2*epsb))^2);
end

function res=k_e(rs,fv,k,epss,epsb)
res=k_a(fv,k,epss,epsb)+k_s(rs,fv,k,epss,epsb);
end

function res=albedo(rs,fv,k,epss,epsb)
res=k_s(rs,fv,k,epss,epsb)/k_e(rs,fv,k,epss,epsb);
end

function res=tao(rs,fv,k,epss,epsb,d)
res=k_e(rs,fv,k,epss,epsb)*d;
end