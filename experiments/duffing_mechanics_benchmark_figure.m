function fig=duffing_mechanics_benchmark_figure(result)
%DUFFING_MECHANICS_BENCHMARK_FIGURE Double-well structural validation.

config=result.config;
double_well=result.double_well;
representative=double_well.representative;
if ~isfield(representative,'topology_valid') || ...
        ~representative.topology_valid
    error('duffing_mechanics_benchmark_figure:InvalidRepresentative', ...
        'The representative identified model has no valid double-well topology.');
end

fig=paperfig.create('double','HeightMm',136, ...
    'Name','Duffing double-well structural validation');
layout=tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');
ax=[nexttile(layout),nexttile(layout),nexttile(layout),nexttile(layout)];

plot_potential(ax(1),representative,config);
plot_basin(ax(2),representative,config);
plot_sensitive_trajectories(ax(3),result);
plot_terminal_statistics(ax(4),double_well);
set(ax(1),'Tag','potential');
set(ax(2),'Tag','basin');
set(ax(3),'Tag','sensitive-trajectories');
set(ax(4),'Tag','terminal-statistics');

paperfig.applyAxes(ax,'Grid',true);
grid(ax(2),'off');
paperfig.labelPanels(ax);
end

function plot_potential(target,representative,config)
x=representative.potential_x;
exact=-0.5*x.^2+0.25*x.^4;
exact=exact-min(exact);
truth=paperfig.methodStyle('Ground truth');
identified=paperfig.methodStyle(config.diagnostic_method);
hold(target,'on');
plot(target,x,exact,'Color',truth.Color, ...
    'LineWidth',truth.LineWidth,'DisplayName','Reference potential');
plot(target,x,representative.potential,'Color',identified.Color, ...
    'LineStyle','--','LineWidth',identified.LineWidth, ...
    'DisplayName','Identified potential');
scatter(target,[-1,1],[0,0],24,'o','MarkerEdgeColor',truth.Color, ...
    'MarkerFaceColor','w','HandleVisibility','off');
identified_well_potential=interp1(x,representative.potential, ...
    representative.stable_equilibria,'linear');
scatter(target,representative.stable_equilibria, ...
    identified_well_potential,24,'d', ...
    'MarkerEdgeColor',identified.Color,'MarkerFaceColor','w', ...
    'HandleVisibility','off');
barrier_potential=interp1(x,representative.potential, ...
    representative.unstable_equilibrium,'linear');
scatter(target,representative.unstable_equilibrium,barrier_potential, ...
    26,'^','MarkerEdgeColor',identified.Color, ...
    'MarkerFaceColor',identified.Color,'HandleVisibility','off');
xlabel(target,'Displacement, x');
ylabel(target,'Potential, V(x)');
legend(target,'Location','north','Box','off','FontSize',7);
end

function plot_basin(target,representative,config)
n_x=numel(config.basin_x_grid);
n_v=numel(config.basin_v_grid);
exact=reshape(representative.exact_terminal_well,n_x,n_v).';
identified=reshape( ...
    representative.identified_terminal_well,n_x,n_v).';
imagesc(target,config.basin_x_grid,config.basin_v_grid,exact,[-1,1]);
set(target,'YDir','normal');
style=paperfig.style();
colormap(target,[hex_to_rgb(style.Colors.Blue); 0.88,0.88,0.88; ...
    hex_to_rgb(style.Colors.Vermillion)]);
basin_bar=colorbar(target);
basin_bar.Ticks=[-1,0,1];
basin_bar.TickLabels={'Left','Unclassified','Right'};
basin_bar.FontName='Arial';
basin_bar.FontSize=6;
hold(target,'on');
mismatch=exact~=identified;
[row,column]=find(mismatch);
if ~isempty(row)
    scatter(target,config.basin_x_grid(column), ...
        config.basin_v_grid(row),7,'x', ...
        'MarkerEdgeColor','#1A1A1A','LineWidth',0.6, ...
        'DisplayName','Reference--identified mismatch');
    legend(target,'Location','southoutside','Box','off', ...
        'FontSize',6,'NumColumns',1);
end
xlabel(target,'Initial displacement, x_0');
ylabel(target,'Initial velocity, v_0');
end

function plot_sensitive_trajectories(target,result)
config=result.config;
double_well=result.double_well;
indices=opposite_basin_indices(double_well);
initial_states=double_well.ensemble_initial_states(:,indices);
time=linspace(0,min(25,config.basin_horizon),501).';
xi=result.representative.xi;
exact_rhs=@(~,state)[state(2);(-config.damping*state(2) ...
    -config.linear_stiffness*state(1) ...
    -config.cubic_stiffness*state(1)^3)];
identified_rhs=@(~,state)(getLibrary(state.', ...
    config.polynomial_degree)*xi).';
colors={'#0072B2','#D55E00'};
hold(target,'on');
for index=1:numel(indices)
    initial_state=initial_states(:,index);
    [~,exact_state]=ode45(exact_rhs,time,initial_state, ...
        config.basin_ode_options);
    try
        [~,identified_state]=ode45(identified_rhs,time,initial_state, ...
            config.basin_ode_options);
    catch
        identified_state=nan(numel(time),2);
    end
    label=sprintf('IC %d: (%.3f, %.3f)',index, ...
        initial_state(1),initial_state(2));
    plot(target,time,exact_state(:,1),'Color',colors{index}, ...
        'LineWidth',1.2,'DisplayName',[label,' reference']);
    plot(target,time,identified_state(:,1),'Color',colors{index}, ...
        'LineStyle','--','LineWidth',1.2, ...
        'DisplayName',[label,' identified']);
end
xlabel(target,'Time, t');
ylabel(target,'Displacement, x');
legend(target,'Location','southoutside','Box','off', ...
    'FontSize',6,'NumColumns',2);
text(target,0.98,0.96,'Solid: reference; dashed: identified', ...
    'Units','normalized','HorizontalAlignment','right', ...
    'VerticalAlignment','top','FontName','Arial','FontSize',7);
end

function indices=opposite_basin_indices(double_well)
nominal_mask=double_well.ensemble_nominal_index==1;
exact=double_well.exact_terminal_well(1,:);
left=find(nominal_mask & exact==-1,1);
right=find(nominal_mask & exact==1,1);
if isempty(left) || isempty(right)
    classified=find(nominal_mask & exact~=0,2);
    if numel(classified)<2
        classified=find(exact~=0,2);
    end
    indices=classified;
else
    indices=[left,right];
end
if numel(indices)~=2
    error('duffing_mechanics_benchmark_figure:MissingSensitiveStates', ...
        'Two classified randomized initial states are required.');
end
end

function plot_terminal_statistics(target,double_well)
n_trials=numel(double_well.basin_agreement);
offset=linspace(-0.08,0.08,n_trials);
agreement=double_well.basin_agreement;
identified_right=double_well.right_fraction_identified;
exact_right=double_well.right_fraction_exact(1);
hold(target,'on');
scatter(target,1+offset,agreement,18,'filled', ...
    'MarkerFaceColor','#0072B2','MarkerFaceAlpha',0.45, ...
    'MarkerEdgeColor','none','DisplayName','Identified models');
scatter(target,2+offset,identified_right,18,'filled', ...
    'MarkerFaceColor','#009E73','MarkerFaceAlpha',0.45, ...
    'MarkerEdgeColor','none','HandleVisibility','off');
errorbar(target,1,double_well.summary.basin_agreement.mean, ...
    double_well.summary.basin_agreement.ci95,'o', ...
    'Color','#0072B2','MarkerFaceColor','w','CapSize',5, ...
    'LineStyle','none','LineWidth',1.2,'HandleVisibility','off');
errorbar(target,2,double_well.summary.right_fraction_identified.mean, ...
    double_well.summary.right_fraction_identified.ci95,'d', ...
    'Color','#009E73','MarkerFaceColor','w','CapSize',5, ...
    'LineStyle','none','LineWidth',1.2,'HandleVisibility','off');
scatter(target,2,exact_right,42,'s','MarkerEdgeColor','#1A1A1A', ...
    'MarkerFaceColor','w','LineWidth',1.1, ...
    'DisplayName','Reference occupancy');
xlim(target,[0.55,2.45]);
ylim(target,[0,1.03]);
xticks(target,[1,2]);
xticklabels(target,{'Basin agreement','Right-well occupancy'});
xtickangle(target,12);
ylabel(target,'Fraction');
legend(target,'Location','southoutside','Box','off','FontSize',6, ...
    'NumColumns',2);
text(target,0.98,0.96,sprintf('%d models; %d paired initial states', ...
    n_trials,size(double_well.ensemble_initial_states,2)), ...
    'Units','normalized','VerticalAlignment','top', ...
    'HorizontalAlignment','right', ...
    'FontName','Arial','FontSize',7);
end

function rgb=hex_to_rgb(value)
value=char(value);
rgb=[hex2dec(value(2:3)),hex2dec(value(4:5)),hex2dec(value(6:7))]/255;
end
