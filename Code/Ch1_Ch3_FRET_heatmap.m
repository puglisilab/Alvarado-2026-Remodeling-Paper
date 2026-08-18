%% Ch1_Ch3_FRET_heatmap
% By Carlos Alvarado 1.24.2023

% Load up the final states file after assignment using assign_states_blue,
% as well as the ttotal file. 

% This first part of the script will extract the states in the format
% necessary for postsyncing, and convert the ttotal into RS format.

[nFrames, nCols] = size(ttotal);
nmol = (nCols - 1)/3;
ttotal_old = ttotal;
ttotal = zeros(nFrames, nmol*4+1);
ttotal(:,1) = ttotal_old(:,1);
ttotal(:,2:4:end) = ttotal_old(:,2:3:end);
ttotal(:,4:4:end) = ttotal_old(:,3:3:end);
ttotal(:,5:4:end) = ttotal_old(:,4:3:end);

time = 0.1;

states_diff = diff(states);

time_length = 1000; % how much to look forward
n0=1;
n1=1;
post_states_FRET_21 = [];



for i = 1:nmol
    blue_state_2to1 = find(states_diff(:,3*i+1) == -1);
    temp = [];
    current_trace = ttotal(:,4*i-2:4*i+1);
%     current_trace_blank = current_trace;
%     current_trace_blank = repmat(current_trace(1,:),nFrames,1);
%     current_trace = vertcat(current_trace_blank, current_trace);
    
    
    if ~isempty(blue_state_2to1) && size(blue_state_2to1,1) == 1 && blue_state_2to1 >= 31
        
        % Event: Transition from state 2 to state 1, i.e. FRET ends
        Current_FRET = current_trace(1:time_length,4);
        %FRET_min = prctile(Current_FRET,10);
        %FRET_max = prctile(Current_FRET,80);
        post_states_FRET_21((1:time_length),n0) = Current_FRET;
%         Ch1_left = mean(Current_Ch1(1:time_length));
%         Ch1_right = mean(Current_Ch1(time_length+2:time_length*2+1));
%         post_states_Ch1_12((1:2*time_length+1),n0) = (Current_Ch1 - Ch1_left)./(Ch1_right - Ch1_left);
        
    end
    n0 = n0+1;
    
    
end


figure() 
Postsync_Choi(post_states_FRET_21,0.1,10,50000,0)
ylim([-0.2,1]);





