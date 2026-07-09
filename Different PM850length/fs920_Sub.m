function [widMin,PkMax] = fs920_Sub(flength)
close all

global V widGP PkGP
% Simulate PM850 and compression
% Written by J.C. Travers, M.H Frosz and J.M. Dudley (2009)

%% Grating parameter
LL_GPlow = 0.1;              % Grating pair lower distance, cm
LL_GPup = 10;                % Grating pair upper distance, cm
N_GP = 100;                  % Number of variation
beta2GP = -0.159;            % GP beta2, ps^2
beta3GP = 6.45e-4;           % GP beta3, ps^3

%% Plugin the parameters of the pulse
tFWHM = 150;                 % pulsewidth, unit fs,200
f_rep = 40;                  % Repetition rate; MHz 
Pave = 300;                  % Averaged power, mW, 
R_cp1 = 0.85;                % Coupling efficiency for at PM850

% flength = 7;                 % fibre length of pm850

t0 = tFWHM/1.763/1000;                    % duration of input [ps]
power = Pave*R_cp1/(f_rep*1e-3*2*t0);     % peak power of input [W]

%%%% ============================= Note =============================  %%%%
% = Pay special attention to avoid the result exceeding the time window = %
n = 2^14;                   % number of grid points
twidth = 50;               % width of time window [ps] 12.5 for original
c = 299792458*1e9/1e12;     % speed of light [nm/ps]
wavelength = 920;           % reference (central) wavelength [nm] 
w0 = (2.0*pi*c)/wavelength; % reference frequency [2*pi*THz]
T = linspace(-twidth/2, twidth/2, n); % time grid
dT = T(2)-T(1); V = 2*pi*(-n/2:n/2-1)'/(n*dT); % frequency grid
omega=fftshift(V);

% === input pulse === %
CC=0;                      % Chirp parameter
betaC=0.38;                 % 0.5
A0 = sqrt(power)*sech(T/t0).*exp(-1i*0.5*CC.*((T./t0).^2));
A = fft(ifft(A0).*exp(1i*0.5*betaC.*(omega').^2));
IW0 = 10.*log10((abs(fftshift(ifft(A0))).^2));
I0 = mat2gray(abs(A).^2); iit=(I0>=0.5);
twid0 = max(T(iit))-min(T(iit));

figure(1); clf;
plot(T,I0,'linewidth',2); title(['wid=' num2str(twid0) 'ps']);
close all

% === fibre parameters for UHNA7 === %
beta2 = 0.07;         % 
beta3 = (0.0)/1000;   % (0.1)/1000
betas = [beta2, beta3];
gamma = 0.007;              % nonlinear coefficient [1/W/m]
loss = 0;                   % loss [dB/m]

% === Raman response === %
fr = 0.18;                  % fractional Raman contribution 0.18
tau1 = 0.0122; tau2 = 0.032;
RT = (tau1^2+tau2^2)/tau1/tau2^2*exp(-T/tau2).*sin(T/tau1);
RT(T<0) = 0;          % heaviside step function

% === simulation parameters === %
nsaves = 200;     % number of length steps to save field at
% propagate field
[Z, AT, AW, W] = gnlse(T, A, w0, gamma, betas, loss, ...
                       fr, RT, flength, nsaves);

%% === plot output from PM850

% figure(1); clf;
lIW = 10.*log10(abs(AW).^2);  % log scale spectral intensity
mlIW = max(max(lIW));         % max value, for scaling plot
WL = 2*pi*c./W; iis = (WL>700 & WL<1100); % wavelength grid
% 
% subplot(121);             
% pcolor(WL(iis), Z, lIW(:,iis)); hold on; % plot as pseudocolor map
% caxis([mlIW-40.0, mlIW]); xlim([700 1100]); shading interp; 
% xlabel('Wavelength (nm)'); ylabel('Distance (m)'); set(gca,'Layer','top');
% set(gca,'Fontsize',15,'LineWidth',1.5); colormap('jet')

lIT = 10*log10(abs(AT).^2); % log scale temporal intensity
mlIT = max(max(lIT));       % max value, for scaling plot

% subplot(122);
% pcolor(T, Z, lIT);          % plot as pseudocolor map
% caxis([mlIT-40.0, mlIT]);  xlim([-30 30]); shading interp;
% xlabel('Delay (ps)'); ylabel('Distance (m)');
% set(gca,'Fontsize',15,'LineWidth',1.5,'Layer','top');
 
%
output_nl=abs(AT).^2; 
outputlog_os=lIW(:,iis);
% I_ac_o=output_nl(end,:); 
% I_ac=abs(fftshift(fft(ifft(I_ac_o).*conj(ifft(I_ac_o)))));
 
% figure(2); clf; 
% subplot(211);
% plot(T,abs(A).^2,T,output_nl(end,:),'LineWidth',2); 
% axis([-30 30 0 inf]);
% set(gca,'Fontsize',15,'LineWidth',1.5);
% subplot(212);
% plot(WL(iis),outputlog_os(end,:),'LineWidth',2); hold on;
% plot(WL(iis),outputlog_os(1,:),'LineWidth',2); hold on;
% xlim([850 980]); ylim([0 inf])
% set(gca,'Fontsize',15,'LineWidth',1.5);

%% === plot output from Grating pair

output_u=AT(end,:); phase_u=phase(output_u);
Iu=abs(output_u).^2; Iu_norm=mat2gray(Iu);
tloc=(Iu_norm>=0.4); phaseT_u=phase_u(tloc);

p=polyfit(T(tloc),phaseT_u,2); 
D_de=linspace(1/p(1),0,100); wid_de=zeros(1,100);
u_com=fft(ifft(output_u).*exp(1i*0.25/p(1).*(omega').^2));

LL_GP=linspace(LL_GPlow,LL_GPup,N_GP);
IGP=zeros(N_GP,n); 
widGP=zeros(1,N_GP); PkGP=zeros(1,N_GP);
uu0=output_u;

for i=1:N_GP
    uu=fft(ifft(uu0).*exp(1i*0.5*beta2GP*((omega').^2)*LL_GP(i)+1i/6*beta3GP*((omega').^3)*LL_GP(i)));
    IGP(i,:)=abs(uu).^2;
    
    IGP_norm=mat2gray(IGP(i,:));
    iit1=(IGP_norm>=0.5);
    widGP(i)=max(T(iit1))-min(T(iit1));
    PkGP(i)=max(IGP(i,:));
end   

%

% figure(3); clf;
% yyaxis left;
% plot(LL_GP,widGP,'.','markersize',10); 
% yyaxis right;
% plot(LL_GP,PkGP,'.','markersize',10); 

widMin = min(widGP);
PkMax = max(PkGP);