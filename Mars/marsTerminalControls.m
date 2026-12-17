function controls = marsTerminalControls(model,central,mode)
%MARSTERMINALCONTROLS Select crease rows for the last Mars increment.
assert(isscalar(central) && ismember(central,1:model.nei), ...
    'The central crease must be an interior crease index.');
switch string(mode)
    case "retained"
        controls = central;
    case "expanded"
        controls = (1:model.nei)';
    case "rim65"
        % Exactly one triangular neighbour marks the rim of a corner gadget.
        tri = model.faces_e(cellfun(@numel,model.faces_v)==3);
        edges = cellfun(@(ids) ids(:),tri,'UniformOutput',false);
        count = accumarray(vertcat(edges{:}),1,[size(model.edges,1),1]);
        rim = find(count(model.creases_idx(:))==1);
        controls = unique([central;rim]);
        assert(numel(rim)==64 && numel(controls)==65, ...
            'Expected 64 rim creases and a separate central crease.');
    otherwise
        error('marsTerminalControls:InvalidMode','Choose retained, expanded or rim65.');
end
end
