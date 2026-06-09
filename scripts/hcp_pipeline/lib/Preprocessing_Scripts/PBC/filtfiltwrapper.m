function  [filtered_signal] = filtfiltwrapper(data, loPassfreq, hiPassfreq, sampleFreq, type)
if loPassfreq ~= 0 && hiPassfreq ~= 0
    [b, a]=butter(3, [(loPassfreq/sampleFreq)*2 (hiPassfreq/sampleFreq)*2]);
    filtered_signal = filtfilt(b, a, double(data));
elseif hiPassfreq == 0
    [b, a]=butter(3, [(loPassfreq/sampleFreq)*2],type);
    filtered_signal = filtfilt(b, a, double(data));
elseif loPassfreq == 0
    [b, a]=butter(3, [(hiPassfreq/sampleFreq)*2],type);
    filtered_signal = filtfilt(b, a, double(data));
end
end