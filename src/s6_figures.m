function s6_figures(S,out)
% Generate all four vector PDF columns and PNG previews used in Section 6.
% Use explicit dimensions so both columns line up when placed side by side.
blue=[0 .447 .741]; red=[.85 .325 .098]; ink=[.08 .08 .08];
names={'s6_att','s6_late','s6_plm20','s6_plm150'};
for j=1:4
    f=figure('Visible','off','Units','points','Position',[50 50 224 310],...
        'Color','w','InvertHardcopy','off','PaperUnits','points',...
        'PaperSize',[224 310],'PaperPosition',[0 0 224 310],'Renderer','painters');
    finish=onCleanup(@() close(f));
    for panel=1:2
        y0=181-153*(panel-1);
        ax=axes(f,'Units','points','Position',[43 y0 174 122],'Box','on',...
            'FontName','Times New Roman','FontSize',9.2,'LineWidth',.7,...
            'TickDir','in','TickLength',[.019 .03],'XMinorTick','on','YMinorTick','on',...
            'XGrid','on','YGrid','on','GridAlpha',.22,'GridColor',[.1 .1 .1]);
        hold(ax,'on')
        xlim(ax,[1 31]); xticks(ax,[2 5 10 15 20 25 30]);
        xlabel(ax,'K','FontAngle','italic','FontSize',11);
        x=linspace(2,30,281);
        if j<=2
            which=["ATT-DID","LATE"];
            r=S.inference; r=r(r.model==which(j) & r.n==3000,:);
            if panel==1
                pred=r.shift(1)*x/r.K(1);
                y1=r.median1; y2=r.median2; tag='Scaled median error';
                if j==1, lim=[-.3 .5]; ytick=-.3:.1:.5;
                else, lim=[-2 .5]; ytick=-2:.5:.5; end
                base=0;
            else
                y1=r.coverage1; y2=r.coverage2; tag='Coverage (%)'; base=95;
                if j==1
                    lim=[90 100]; ytick=90:2:100; pred=95+zeros(size(x));
                else
                    lim=[85 100]; ytick=85:5:100;
                    t=S.lambda*x/sqrt(3000*S.sigma);
                    z=1.959963984540054;
                    pred=50*(erfc((t-z)/sqrt(2))-erfc((t+z)/sqrt(2)));
                end
            end
            if j==2, plot(ax,[1,31],[base base],':','Color',[.38 .38 .38]); end
            l1=plot(ax,r.K,y1,'-o','Color',blue,'MarkerFaceColor',blue,...
                'MarkerSize',4.6,'LineWidth',1.05);
            l2=plot(ax,r.K,y2,'-s','Color',red,'MarkerFaceColor',red,...
                'MarkerSize',3.9,'LineWidth',1.05);
            d=plot(ax,x,pred,'--','Color',ink,'LineWidth',1);
            handles=[l1 l2 d]; labels={'DML1','DML2','Prediction'}; corner='southwest';
        else
            r=S.accuracy; g=[-20 -150]; g=g(j-2); r=r(r.gamma==g,:);
            h=S.c(j-2)*(3000*(1-1./x)).^(-.2);
            b=sqrt(3000)*85*g*h.^4/100;
            if panel==1
                tag='\surd{\itn} |Bias|'; pred=abs(b);
                y2=r.abs_bias_sim; bars=1.96*r.bias_se;
                if j==3, lim=[.018 .042]; ytick=.02:.005:.04;
                else, lim=[.14 .32]; ytick=.15:.03:.3; end
            else
                tag='{\itn} \cdot MSE'; pred=1+b.^2;
                y2=r.mse_sim; bars=1.96*r.mse_se;
                if j==3, lim=[.998 1.028]; ytick=1:.005:1.025;
                else, lim=[1 1.11]; ytick=1:.02:1.1; end
            end
            errorbar(ax,r.K,y2,bars,'LineStyle','none','Color',red,...
                'LineWidth',.8,'CapSize',5.5);
            l2=plot(ax,r.K,y2,'-s','Color',red,'MarkerFaceColor',red,...
                'MarkerSize',3.9,'LineWidth',1.05);
            d=plot(ax,x,pred,'--','Color',ink,'LineWidth',1);
            handles=[l2 d]; labels={'DML2','Prediction'}; corner='northeast';
        end
        % Paper limits are held fixed unless a short or independent run
        % produces points outside them. In that case include all observations.
        values=[y2(:);pred(:)];
        if j<=2, values=[values;y1(:)]; else, values=[values;y2-bars;y2+bars]; end
        if min(values)<lim(1) || max(values)>lim(2)
            pad=.07*max(max(values)-min(values),1e-6);
            ylim(ax,[min(values)-pad max(values)+pad]);
        else
            ylim(ax,lim); yticks(ax,ytick);
        end
        ylabel(ax,tag,'FontSize',10.5);
        lg=legend(ax,handles,labels,'Location',corner,'FontName','Times New Roman',...
            'FontSize',8.2,'Box','on','EdgeColor',[.6 .6 .6],'LineWidth',.4,...
            'AutoUpdate','off');
        lg.ItemTokenSize=[17 8];
        ax.Position=[43 y0 174 122];
    end
    print(f,fullfile(out,[names{j} '.pdf']),'-dpdf','-painters');
    print(f,fullfile(out,[names{j} '.png']),'-dpng','-r220');
    clear finish
end
end
