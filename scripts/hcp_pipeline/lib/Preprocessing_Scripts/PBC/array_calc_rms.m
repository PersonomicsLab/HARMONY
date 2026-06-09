function [totrms rms]=array_calc_rms(array)
    rms=sqrt(mean(array.^2));
    totrms=sqrt(sum(rms.^2));
end
