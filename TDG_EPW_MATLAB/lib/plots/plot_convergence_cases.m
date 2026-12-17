function plot_convergence_cases(cases,P_vec,err_PPW,err_EPW)
    % One convergence plot (relative H1 error versus P, PPW and EPW) per test case of the H1 projections.
    for i_case = 1:numel(cases)
        fig = figure('Name',sprintf('Convergence, case %d',i_case)); movegui(fig,'center');
        loglog(P_vec,err_PPW(:,i_case),'-o',P_vec,err_EPW(:,i_case),'-s','LineWidth',2,'MarkerSize',7);
        grid on; 
        set(gca,'TickLabelInterpreter','latex','FontSize',11,'XTick',P_vec);
        xlabel('$P$','Interpreter','latex','FontSize',13);
        ylabel('Relative $H^1_\kappa$-error','Interpreter','latex','FontSize',13);
        title(cases(i_case).label,'Interpreter','latex','FontSize',13);
        legend({'PPW','EPW'},'Location','northeast','Interpreter','latex','FontSize',10);
    end
end
 