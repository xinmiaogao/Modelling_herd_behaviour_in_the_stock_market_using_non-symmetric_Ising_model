%Set the initial conditions
Temperatures = logspace(-1,3,100);
BurnIn = 10000;
Samples = 50000;
GridSize = 50;
N = GridSize*GridSize;
InitialProb = 0.7;
InitialGrid = 2*(rand(GridSize,GridSize)<InitialProb)-1;
RealInitialProb = sum(InitialGrid == 1,'all')/N;

%Energy
function Energy = E(Grid,GridSize)
Energy = 0;
for i = 1:GridSize
    for j = 1:GridSize-1
        Energy = Energy - Grid(i,j)*Grid(i,j+1);
    end
end
for i = 1:GridSize-1
    for j = 1:GridSize
        Energy = Energy - Grid(i,j)*Grid(i+1,j);
    end
end
end

%Metropolis-Hastings algorithm
function [OutputGrid,p,AcceptProb] = MH(InputGrid,GridSize,p,N,Temperature)
OldEnergy = E(InputGrid,GridSize);
OutputGrid = InputGrid;
%Decide to flip +1 or -1
%Flip -1 to +1
if rand <= p
    [Row,Col] = find(InputGrid == -1);
    if isempty(Row)
        OutputGrid = InputGrid;
        AcceptProb = NaN;
        return;
    end
    idx = randi([1,length(Row)]);
    RowToFlip = Row(idx);
    ColToFlip = Col(idx);
    OutputGrid(RowToFlip,ColToFlip) = -OutputGrid(RowToFlip,ColToFlip);
    NewEnergy = E(OutputGrid,GridSize);
    DeltaEnergy = NewEnergy - OldEnergy;
    Ratio = ((1-p)*((1-p)*N-1))/(p*(p*N+1));
    NewProb = (p*N+1)/N;
    AcceptProb = min(1,exp(-DeltaEnergy/Temperature)*Ratio);
%Flip +1 to -1
else
    [Row,Col] = find(InputGrid == 1);
    if isempty(Row)
        OutputGrid = InputGrid;
        AcceptProb = NaN;
        return;
    end
    idx = randi([1,length(Row)]);
    RowToFlip = Row(idx);
    ColToFlip = Col(idx);
    OutputGrid(RowToFlip,ColToFlip) = -OutputGrid(RowToFlip,ColToFlip);
    NewEnergy = E(OutputGrid,GridSize);
    DeltaEnergy = NewEnergy - OldEnergy;
    Ratio = (p*(p*N-1))/((1-p)*((1-p)*N+1));
    NewProb = (p*N-1)/N;
    AcceptProb = min(1,exp(-DeltaEnergy/Temperature)*Ratio);
end
%Decide to accept the proposal
if rand <= AcceptProb
    p = NewProb;
else
    OutputGrid = InputGrid;
end
end

%Sampling
MeanProbs = zeros(1,length(Temperatures));
for i = 1:length(Temperatures)
    Probs = zeros(1,Samples);
    Grid = InitialGrid;
    p = RealInitialProb;
    for m = 1:BurnIn
        [Grid,p,~] = MH(Grid,GridSize,p,N,Temperatures(i));
    end
    for n = 1:Samples
        [Grid,p,AcceptProb] = MH(Grid,GridSize,p,N,Temperatures(i));
        Probs(n) = AcceptProb;
    end
    MeanProbs(i) = mean(Probs);
end

%Plotting
figure;
semilogx(Temperatures,MeanProbs,'blue','LineWidth',2);
xlabel('Temperatures','FontSize',15);
ylabel('Mean Acceptance Probabilities','FontSize',15);
grid on
