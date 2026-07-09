clear

NL=50;
L_PM850 = linspace(2,20,NL);
widL = zeros(1,NL);
PkL = zeros(1,NL);

for i=1:NL
    
   [widL(i),PkL(i)]=fs920_Sub(L_PM850(i));
   disp([i]);
end

%%
figure(1); clf;
yyaxis left;
plot(L_PM850,widL.*1e3,'.','markersize',15); 
set(gca,'linewidth',1.5,'fontsize',15);
xlabel('PM850 length (m)'); ylabel('Width(fs)');
yyaxis right;
plot(L_PM850,PkL./1e3,'.','markersize',15); 
set(gca,'linewidth',1.5,'fontsize',15);
xlabel('PM850 length (m)'); ylabel('Peak power(kW)');