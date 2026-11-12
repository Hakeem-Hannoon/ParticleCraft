%% Fresh first-passage simulation versus the backward equation
% Standalone: all observations are embedded. No external data or helper functions.
clear; close all; clc;
%% Parameters and display
a=.05; b=4; R0=1; T=2; kappas=[0 4 6];
fontSize=12; colours=[0 .35 .65;.85 .33 .10;.25 .60 .35];
set(groot,'defaultTextInterpreter','latex','defaultAxesTickLabelInterpreter','latex','defaultLegendInterpreter','latex');
%% Simulation observations: time, inward fraction/lower/upper, outward fraction/lower/upper
data{1}=[0.25 0.03125 0.015918258891511296 0.060441606507743162 0.08984375 0.060613367266212581 0.13120151495813509;
0.5 0.05078125 0.029913811386553534 0.084931059621065327 0.34765625 0.29196088318828545 0.40785607306647226;
0.75 0.05859375 0.035826607633175092 0.094412265617789551 0.49609375 0.43535888592634564 0.55694411295198143;
1 0.06640625 0.041870722859168437 0.10376215263514196 0.640625 0.58016854398779338 0.69692349639243034;
1.25 0.07421875 0.048026107191811204 0.11300077054584494 0.70703125 0.64854790464664558 0.75939315480201697;
1.5 0.0859375 0.057435579036266712 0.12668230206640807 0.73828125 0.68119570650928962 0.78832136191275592;
1.75 0.09765625 0.067024022222153423 0.14018486224554 0.79296875 0.73918236141103066 0.83809272271443525;
2 0.10546875 0.073501911376571208 0.14910097533446798 0.81640625 0.76442325963197477 0.8590338312235285];
data{2}=[0.25 0.12890625 0.093280779925550839 0.17550411351552564 0.03515625 0.018604096092635542 0.065452770428291798;
0.5 0.2890625 0.23697330037118261 0.34738863905848194 0.140625 0.10333688392273097 0.18853901288336414;
0.75 0.375 0.31795501653541774 0.43574094757105014 0.21875 0.17247159781992549 0.27334432141962717;
1 0.4453125 0.38568587527356124 0.5065561090230184 0.29296875 0.240606845197983 0.35145209535335431;
1.25 0.5 0.43920555858906296 0.56079444141093704 0.34375 0.28826407712322777 0.40385587800985701;
1.5 0.52734375 0.46623469425012659 0.58764431360158353 0.37109375 0.31422929161013569 0.43176967137465927;
1.75 0.54296875 0.48176064089243048 0.60290637144597126 0.3828125 0.32541850659833582 0.44367145975147781;
2 0.55078125 0.48954576485209539 0.61051524972965188 0.39453125 0.33664349360941154 0.45553747610542067];
data{3}=[0.25 0.19140625 0.14791734057779737 0.24401957081004516 0.04296875 0.024159813300607562 0.075291055463665546;
0.5 0.41796875 0.35919855391479266 0.47916442253007691 0.0859375 0.057435579036266712 0.12668230206640807;
0.75 0.5390625 0.47787362687823687 0.59909638433849199 0.1484375 0.11009474695863961 0.19717515209080125;
1 0.6484375 0.58814795342389137 0.704338089199678 0.1796875 0.13750213221413665 0.23134377580868726;
1.25 0.6953125 0.63638627150721028 0.74846378457643359 0.2109375 0.16542210475657976 0.26499981223962715;
1.5 0.7109375 0.65261136094151817 0.76302669962881742 0.21875 0.17247159781992549 0.27334432141962717;
1.75 0.73828125 0.68119570650928962 0.78832136191275592 0.23046875 0.18309357605673399 0.28581334654783735;
2 0.74609375 0.68940971719732025 0.79550135346807116 0.23828125 0.19020540036637049 0.29409552448154658];
%% Backward PDE solved separately for each attraction strength
allSolutions=cell(3,1); gridChanges=zeros(3,1);
for setting=1:3
 delta=3-kappas(setting)/2;
outputTimes=unique([0 linspace(0,T,401) data{setting}(:,1)'])';
nodeCounts=[513 1025]; baseSteps=[8192 16384];
solutions=cell(2,1);
for resolution=1:2
    y=unique([linspace(log(a),log(b),nodeCounts(resolution)) log(R0)])';
    radius=exp(y); leftWidth=y(2:end-1)-y(1:end-2);
    rightWidth=y(3:end)-y(2:end-1);
    diffusion=2./radius(2:end-1); drift=(delta-2)./radius(2:end-1);
    leftRate=2*diffusion./(leftWidth.*(leftWidth+rightWidth))-drift.*rightWidth./(leftWidth.*(leftWidth+rightWidth));
    rightRate=2*diffusion./(rightWidth.*(leftWidth+rightWidth))+drift.*leftWidth./(rightWidth.*(leftWidth+rightWidth));
    bad=leftRate<=0 | rightRate<=0;
    leftRate(bad)=2*diffusion(bad)./(leftWidth(bad).*(leftWidth(bad)+rightWidth(bad)))+max(-drift(bad),0)./leftWidth(bad);
    rightRate(bad)=2*diffusion(bad)./(rightWidth(bad).*(leftWidth(bad)+rightWidth(bad)))+max(drift(bad),0)./rightWidth(bad);
    nInterior=numel(leftRate); row=(1:nInterior)';
    generator=sparse([row;row(2:end);row(1:end-1)], ...
        [row;row(1:end-1);row(2:end)], ...
        [-(leftRate+rightRate);leftRate(2:end);rightRate(1:end-1)],nInterior,nInterior);
    boundary=zeros(nInterior,2); boundary(1,1)=leftRate(1); boundary(end,2)=rightRate(end);
    scale=min(a,T)/32;
    timeMesh=unique([outputTimes;scale*expm1(linspace(0,log1p(T/scale),baseSteps(resolution)+1))']);
    timeMesh=timeMesh(timeMesh>=0 & timeMesh<=T);
    [isOutput,outputIndex]=ismember(timeMesh,outputTimes);
    values=zeros(nInterior,2); output=zeros(numel(outputTimes),2);
    identity=speye(nInterior);
    [~,initialIndex]=min(abs(y-log(R0)));
    for step=2:numel(timeMesh)
        dt=timeMesh(step)-timeMesh(step-1);
        values=(identity-dt*generator)\(values+dt*boundary);
        if isOutput(step)
            output(outputIndex(step),:)=values(initialIndex-1,:);
        end
    end
    assert(all(output(:)>=-1e-12 & output(:)<=1+1e-12));
    assert(all(sum(output,2)<=1+1e-10));
    solutions{resolution}=output;
end

 allSolutions{setting}=solutions{2};
 gridChanges(setting)=max(abs(solutions{2}(:)-solutions{1}(:)));
end
%% Plot probabilities and pointwise binomial intervals
fig=figure('Color','w','Position',[60 60 1100 450]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
for side=1:2
 ax=nexttile; hold on;
 for setting=1:3
  aa=data{setting}; col=2+3*(side-1);
  curves(setting)=plot(outputTimes,allSolutions{setting}(:,side),...
   '-','Color',colours(setting,:),'LineWidth',1.3);
  errorbar(aa(:,1),aa(:,col),aa(:,col)-aa(:,col+1),aa(:,col+2)-aa(:,col),...
   'o','Color',colours(setting,:),'MarkerFaceColor',colours(setting,:),...
   'MarkerSize',4,'LineWidth',.9,'CapSize',4,'LineStyle','none');
 end
 xlabel('$t$');
 if side==1, ylabel('$U_a(t,R_0),\widehat F_a(t)$');
 else, ylabel('$U_b(t,R_0),\widehat F_b(t)$'); end
 xlim([0,T]); ylim([0,1]); grid on; box on; set(ax,'FontSize',fontSize);
 legend(curves,{'$\kappa=0$','$\kappa=4$','$\kappa=6$'},'Location','northwest');
end
%% Export vector figure, preview and PDE convergence diagnostic
allAxes=findall(fig,'Type','axes');
for axesIndex=1:numel(allAxes)
 allAxes(axesIndex).Toolbar.Visible='off'; disableDefaultInteractivity(allAxes(axesIndex));
end
drawnow;
exportgraphics(fig,fullfile(pwd,'acceptance_first_passage.pdf'),'ContentType','vector');
exportgraphics(fig,fullfile(pwd,'acceptance_first_passage.png'),'Resolution',180);
fid=fopen('pde_validation.json','w');
fprintf(fid,'%s',jsonencode(struct('kappa',kappas,'max_grid_difference',gridChanges,...
 'node_counts',nodeCounts,'time_steps',baseSteps))); fclose(fid);
predictions=cell(3,1); for setting=1:3, predictions{setting}=interp1(outputTimes,allSolutions{setting},data{setting}(:,1)); end; fid=fopen('reference_predictions.json','w'); fprintf(fid,'%s',jsonencode(struct('predictions',{predictions},'grid_changes',gridChanges))); fclose(fid); disp(gridChanges);
