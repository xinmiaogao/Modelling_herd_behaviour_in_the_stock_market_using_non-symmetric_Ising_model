Temperatures = logspace(-1,3,100);
BurnIn = 10000;
Samples = 50000;
%create initial sequence
GridSize = 50;
N = GridSize*GridSize;
InitialGrid = 2*(rand(GridSize,GridSize)<0.7)-1;
%energy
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
function [OutputGrid,Magnetisation] = MH(InputGrid,GridSize,Temperature)
OldEnergy = E(InputGrid,GridSize);
OutputGrid = InputGrid;

Row = randi(GridSize);
Col = randi(GridSize);
OutputGrid(Row,Col) = -OutputGrid(Row,Col);
NewEnergy = E(OutputGrid,GridSize);
DeltaEnergy = NewEnergy - OldEnergy;
AcceptProb = min(1,exp(-DeltaEnergy/Temperature));

if rand <= AcceptProb
    Magnetisation = mean(OutputGrid,"all");
else
    OutputGrid = InputGrid;
    Magnetisation = mean(InputGrid,"all");
end
end

%sampling
MeanMags = zeros(1,length(Temperatures));
for i = 1:length(Temperatures)
    Mags = zeros(1,Samples);
    Grid = InitialGrid;
    for m = 1:BurnIn
        [Grid,~] = MH(Grid,GridSize,Temperatures(i));
    end
    for n = 1:Samples
        [Grid,Magnetisation] = MH(Grid,GridSize,Temperatures(i));
        Mags(n) = abs(Magnetisation);
    end
    MeanMags(i) = mean(Mags);
end

%plotting
figure;
semilogx(Temperatures,MeanMags,'black','LineWidth',2);
xlabel('Temperatures','FontSize',15);
ylabel('Mean Magnetisations','FontSize',15);
legend('2D Symmetric')
grid on
