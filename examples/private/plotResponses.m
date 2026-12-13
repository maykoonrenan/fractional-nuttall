function plotResponses(u, magnitude, scale)
%PLOTRESPONSES Apply the same colors and line styles to both examples.
    colors = [33 76 172; 204 82 18; 0 128 115] / 255;
    styles = {'-', '--', '-.'};
    if strcmp(scale, 'dB')
        positive = u > 0;
        u = u(positive);
        magnitude = 20 * log10(max(magnitude(:, positive), 1e-7));
    end
    hold on
    for j = 1:size(magnitude, 1)
        plot(u, magnitude(j, :), styles{j}, 'Color', colors(j, :), 'LineWidth', 1.5)
    end
    if strcmp(scale, 'dB')
        set(gca, 'XScale', 'log', 'XTick', [0.1 0.5 1 2 5 10 20 40 64], ...
            'XTickLabel', {'0.1','0.5','1','2','5','10','20','40','64'})
        xlim([0.1 64])
        ylim([-140 3])
    end
    set(gca, 'Box', 'off', 'FontSize', 10, 'TickDir', 'out')
    grid on
    hold off
end
