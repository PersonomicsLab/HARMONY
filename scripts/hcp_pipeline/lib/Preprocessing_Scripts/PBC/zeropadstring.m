function [string] = zeropadstring(number,Finallength)
%Zero pad a string give the number and the appropriate length of the output
    string=num2str(number);
    while length(string) < Finallength
        string=addazero(string);
    end
end

function [string] = addazero(string)
    string = [ '0' string ];
end