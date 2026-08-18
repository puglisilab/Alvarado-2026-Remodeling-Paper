%% mRNA_extension_40S_loading_heatmap
% By Carlos Alvarado 10.25.2025

%Load HMM and ttotal files

%Df = input('Enter desired Delivery Frame -> ');
%Exposure = input('Enter the Exposure Time (1/framerate) -> ');

[nFrames, nCols] = size(ttotal);
nmol = (nCols - 1)/4;

time = 0.1;

Ch2 = HMM(:,:,2);
Ch3 = HMM(:,:,3);

Ch2_diff = diff(Ch2);
Ch3_diff = diff(Ch3);

time_length = 500; % how much to look forward
n0=1;
n1=1;
mRNA_extension = [];
S_loading = [];



for i = 1:nmol
    Ch3_first_extension = find(Ch3_diff(:,i) == -70,1,'first');
    Ch2_40S_loads = find(Ch2_diff(:,i) == 90,1,'first');
    temp = [];
    current_trace = ttotal(:,4*i-2:4*i+1);
%     current_trace_blank = current_trace;
%     current_trace_blank = repmat(current_trace(1,:),nFrames,1);
%     current_trace = vertcat(current_trace_blank, current_trace);
    
    
    if ~isempty(Ch3_first_extension) && ~isempty(Ch2_40S_loads)
        
        % Event: Transition from state 2 to state 1, i.e. FRET ends
        %Current_Ch2 = current_trace(Ch3_first_extension-50:Ch3_first_extension+time_length,2);
        Current_Ch2 = current_trace(:,2);
        Current_Ch3 = current_trace(:,3);
        Ch2_min_preextension = mean(Current_Ch2(Ch3_first_extension-50:Ch3_first_extension-1,1));
        %Ch2_min_preloading = mean(Current_Ch2(Ch3_first_extension:min(Ch3_first_extension+50,Ch2_40S_loads-1),1));
        %Ch2_min = mean(Current_Ch2(Ch3_first_extension-50:min(Ch3_first_extension+50,Ch2_40S_loads-1),1));
        Ch2_max_post_loading = mean(Current_Ch2(Ch2_40S_loads:Ch2_40S_loads+100,1));
        Ch3_min = mean(Current_Ch3(Ch3_first_extension:min(Ch3_first_extension+50,Ch2_40S_loads-1),1));
        Ch3_max = mean(Current_Ch3(Ch3_first_extension-50:Ch3_first_extension-1,1));
        Ch3_min_postload = mean(Current_Ch3(Ch2_40S_loads:Ch2_40S_loads+100,1));
        
        Ch2_preextension = (Current_Ch2(Ch3_first_extension-50:Ch3_first_extension-1,1) - Ch2_min_preextension)/(Ch2_max_post_loading-Ch2_min_preextension);
        Ch2_preloading = (Current_Ch2(Ch3_first_extension:Ch2_40S_loads-1,1) - Ch2_min_preextension)/(Ch2_max_post_loading-Ch2_min_preextension);
        Ch2_post_loading = (Current_Ch2(Ch2_40S_loads:end,1) - Ch2_min_preextension)/( Ch2_max_post_loading-Ch2_min_preextension);
        Ch3_pre_loading = (Current_Ch3(Ch3_first_extension-50:Ch2_40S_loads-1,1) - Ch3_min)*0.6/(Ch3_max-Ch3_min)+0.2;
        Ch3_post_loading = (Current_Ch3(Ch2_40S_loads-1:end,1) - Ch3_min)*0.6/(Ch3_max- Ch3_min)+0.2;

        
        Current_Ch2 = [Ch2_preextension; Ch2_preloading; Ch2_post_loading];
        Current_Ch3 = [Ch3_pre_loading; Ch3_post_loading];

        %Ch3_min = prctile(Current_Ch3,5);
        %Ch3_max = prctile(Current_Ch3,95);
        mRNA_extension = [mRNA_extension, Current_Ch3(1:51+time_length,1)];
        S_loading = [S_loading, Current_Ch2(1:51+time_length,1)];
%         Ch1_left = mean(Current_Ch1(1:time_length));
%         Ch1_right = mean(Current_Ch1(time_length+2:time_length*2+1));
%         post_states_Ch1_12((1:2*time_length+1),n0) = (Current_Ch1 - Ch1_left)./(Ch1_right - Ch1_left);
        
    end
    n0 = n0+1;
    
    
end

figure() 
Postsync_Choi(mRNA_extension,0.1,10,100,50)
ylim([-0.2,1.2]);


figure() 
Postsync_Choi(S_loading,0.1,10,100,50)
ylim([-0.2,1.2]);

