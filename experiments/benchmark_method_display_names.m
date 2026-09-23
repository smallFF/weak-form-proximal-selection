function labels = benchmark_method_display_names(methods)
%BENCHMARK_METHOD_DISPLAY_NAMES Expose projection and optimizer in labels.

arguments
    methods string
end

labels = methods;
for index = 1:numel(methods)
    switch methods(index)
        case "Standard SINDy"
            labels(index) = "FD-STLS";
        case "Weak SINDy"
            labels(index) = "WF-STLS";
        case "SR3-L0"
            labels(index) = "WF-SR3-L0";
        case "L1"
            labels(index) = "WF-PG-L1";
        case "L1/2"
            labels(index) = "WF-PG-L1/2";
        case "Log"
            labels(index) = "WF-PG-Log";
        case "Rat"
            labels(index) = "WF-PG-Rat";
        case "ArcTan"
            labels(index) = "WF-PG-ArcTan";
        case "S-ArcTan"
            labels(index) = "WF-PG-S-ArcTan";
        otherwise
            labels(index) = methods(index);
    end
end
end
