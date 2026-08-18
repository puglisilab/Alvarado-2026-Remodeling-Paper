%Analysis to analyze multiple yellow binding events within a single trace
%y state is currently set to 100
%make sure to update the difference below if different

%load(settings_now.filename);
%load([settings_now.filename '_state_assign_HMM']);
%states = settings_now.statesInt;

[r c d] = size(HMM);

Df = input('Enter desired Delivery Frame -> ');
Exposure = input('Enter the Exposure Time (1/framerate) -> ');

Cy3p5_uncorrected_arrivaltimes = zeros(1, c);
Cy3p5_uncorrected_departuretimes = zeros(1,c);

yellow_HMM = HMM(:,:,2);
yellow_HMM(1,:) = zeros(1,size(yellow_HMM,3)); %add a frame to beginning for events that start at zero
yellow_HMM(end,:) = zeros(1,size(yellow_HMM,3)); %remove last frame so matrix dimensions still agree
yellow_diff = diff(yellow_HMM);

% Ch1 = ttotal(:,2:4:end);
% Ch3 = ttotal(:,4:4:end);
% FRET = Ch3 ./ (Ch1 + Ch3);

n0 = 1;

%all association events
yellow_association = [];
yellow_lifetime = [];

%first association events, currently from time zero
yellow_firstassociation = [];
yellow_firstlifetime = [];
%red_firstFRET = [];

%final eIF1 association time and departure time relative to tRNA loading, for approximating the slow
%step length
yellow_finalassociation = [];
yellow_finaldeparturetime = [];

%kinetics for the rest of the binding events on a molecule
yellow_reassociation = [];
yellow_multi_lifetimes = [];
%red_multi_FRET = [];

binding_events = [];

for i = 1:c
            %looks for red binding events
            yellow_transit_up = find(yellow_diff(:,i) > 69);
            yellow_transit_down = find(yellow_diff(:,i) < -69);
            events = numel(yellow_transit_up);
            binding_events = [binding_events;events];
            
            %current_trace = FRET(:,i);
            
            if  ~isempty(yellow_transit_up) %checks to make sure red_transit_up is NOT empty
            
            yellow_lifetime = [yellow_lifetime; yellow_transit_down - yellow_transit_up];
            yellow_association = [yellow_association; yellow_transit_up - [0;yellow_transit_down(1:end-1)]];
      
            yellow_firstassociation = [yellow_firstassociation; yellow_transit_up(1)];
            yellow_firstlifetime = [yellow_firstlifetime; yellow_transit_down(1) - yellow_transit_up(1)];
            %red_firstFRET = [red_firstFRET; current_trace(yellow_transit_up(1):red_transit_down(1))];
            
            yellow_reassociation = [yellow_reassociation; yellow_transit_up(2:end) - yellow_transit_down(1:end-1)]; 
            yellow_multi_lifetimes = [yellow_multi_lifetimes; yellow_transit_down(2:end) - yellow_transit_up(2:end)];
            
            yellow_finalassociation = [yellow_finalassociation; yellow_transit_up(events) - yellow_transit_up(1)];
            yellow_finaldeparturetime = [yellow_finaldeparturetime; yellow_transit_down(events) - yellow_transit_up(1)];
            
                for x = 2:events
                %red_multi_FRET = [red_multi_FRET; current_trace(yellow_transit_up(x):red_transit_down(x))];
                end
            end
end


% X_first = linspace(0,1.2, 51);
% N_first = size(transpose(red_firstFRET));
% Y_first = histcounts(transpose(red_firstFRET),X_first);
% Y_norm_first = Y_first(1,:)/N_first(1,2);
% X_bin_first = (X_first(1:50) + X_first(2:51) ) ./2;

% correct for delivery frame and convert to time
yellow_association = (yellow_association-Df)*Exposure;
yellow_lifetime = (yellow_lifetime)*Exposure;

yellow_firstassociation = (yellow_firstassociation-Df)*Exposure;
yellow_firstlifetime = (yellow_firstlifetime)*Exposure;

yellow_reassociation = (yellow_reassociation)*Exposure;
yellow_multi_lifetimes = (yellow_multi_lifetimes)*Exposure;

yellow_finalassociation = (yellow_finalassociation-Df)*Exposure;
yellow_finaldeparturetime = (yellow_finaldeparturetime)*Exposure;


%calculate CDFs
[P_yellow_association X_yellow_association] = cdfcalc(yellow_association);
 P_yellow_association(1) = []; 
 
[P_yellow_lifetime X_yellow_lifetime] = cdfcalc(yellow_lifetime);
 P_yellow_lifetime(1) = []; 
 
 [P_yellow_firstassociation X_yellow_firstassociation] = cdfcalc(yellow_firstassociation);
 P_yellow_firstassociation(1) = []; 
 
[P_yellow_firstlifetime X_yellow_firstlifetime] = cdfcalc(yellow_firstlifetime);
 P_yellow_firstlifetime(1) = []; 
 
 [P_yellow_reassociation X_yellow_reassociation] = cdfcalc(yellow_reassociation);
 P_yellow_reassociation(1) = []; 
 
[P_yellow_multi_lifetimes X_yellow_multi_lifetime] = cdfcalc(yellow_multi_lifetimes);
 P_yellow_multi_lifetimes(1) = []; 

[P_yellow_finalassociation X_yellow_finalassociation] = cdfcalc(yellow_finalassociation);
P_yellow_finalassociation(1) = [];

[P_yellow_finaldeparture X_yellow_finaldeparture] = cdfcalc(yellow_finaldeparturetime);
P_yellow_finaldeparture(1) = [];


% X_multi = linspace(0,1.2, 51);
% N_multi = size(transpose(red_multi_FRET));
% Y_multi = histcounts(transpose(red_multi_FRET),X_multi);
% Y_norm_multi = Y_multi(1,:)/N_multi(1,2);
% X_bin_multi = (X_multi(1:50) + X_multi(2:51) ) ./2;


