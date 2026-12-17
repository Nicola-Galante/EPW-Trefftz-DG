function log_colorbar_ticks(cb,lim)
    % Ticks of the colorbar cb of a log color scale with limits lim.  
    expo = ceil(log10(lim(1))):floor(log10(lim(2)));
    if numel(expo) >= 3 
        cb.Ticks = 10.^expo(1:ceil(numel(expo)/6):end);
    else
        log_lim = log10(lim);
        ticks = 10.^linspace(log_lim(1)+.05*diff(log_lim),log_lim(2)-.05*diff(log_lim),4);
        cb.Ticks = unique(round(ticks,2,'significant'));
    end 
end
