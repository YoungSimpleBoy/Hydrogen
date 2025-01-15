function text_show(x, ftsize)
clf
switch nargin
    case 1
        ftsize = 16;
end
text_figure = text('Interpreter','latex','String',['$$',latex(simplify(x)),'$$']);
text_figure.Color = [240 240 240]./255;
text_figure.Position = [-0.125,0.9];
text_figure.FontSize = ftsize;
ax = gca;  fig = gcf;
ax.XTick = [];  ax.YTick = [];
ax.XAxis.Visible = 'off';  ax.YAxis.Visible = 'off';
ax.Color = [51 51 51]./255;
fig.Color = [51 51 51]./255;
end