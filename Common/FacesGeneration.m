function [faces_v, faces_e, vertices_outer_idx, vertices_outer,vertices_inner_idx, ...
    vertices_inner, sides_idx ,sides, creases_idx, creases] = FacesGeneration(V, E)
% EXTRACT_FACES_CCW Extract all closed polygon faces (counter-clockwise order) from a planar graph.
% Distinguishes the outer boundary face and classifies vertices/edges as outer or inner.
% 
% Inputs:
%   V - [n x 3] array of vertex coordinates.
%   E - [m x 2] array of edges (each row is a pair of vertex indices).
%
% Outputs:
%   Faces_v       - struct array of faces, each with .vertices = [v1,...,vK] (indices of face vertices in CCW order)
%   Faces_e       - struct array of faces, each with .edges    = [e1,...,eK] (indices of edges bounding the face)
%   iVerticesOuter - indices of outer boundary vertices
%   VerticesOuter  - coordinates of outer boundary vertices (each row corresponds to iVerticesOuter)
%   iVerticesInner - indices of inner (non-boundary) vertices
%   VerticesInner  - coordinates of inner vertices
%   iEdgesOuter    - indices of outer boundary edges (in the input edge list E)
%   EdgesOuter     - list of outer edges (each row is a pair of vertex indices from E defining an outer edge)
%   iEdgesInner    - indices of inner edges
%   EdgesInner     - list of inner edges (each row is a pair of vertex indices from E defining an inner edge)

    nE=size(E,1);
    nV=size(V,1);
    % Construct half-edge list: [start, end, angle, edge_id]
    HE = zeros(2*nE, 4);
    for eid = 1:nE
        u = E(eid, 1); 
        v = E(eid, 2);
        pu = V(u, :); 
        pv = V(v, :);
        ang_uv = mod(atan2(pv(2)-pu(2), pv(1)-pu(1)), 2*pi);
        ang_vu = mod(atan2(pu(2)-pv(2), pu(1)-pv(1)), 2*pi);
        HE(2*eid-1, :) = [eid, u, v, ang_uv];
        HE(2*eid, :) = [eid, v, u, ang_vu]; 
    end
    nHE = 2*nE;

    % Collect and sort outgoing half-edges for each vertex by angle
    outgoing = cell(nV, 1);
    for i = 1:nHE
        startVertex = HE(i, 2);
        outgoing{startVertex}(end+1) = i;
    end
    for w = 1:nV
        idxs = outgoing{w};
        if isempty(idxs), continue; end
        % sort by angle (ascending)
        [~, ord] = sort(HE(idxs, 4), 'ascend');
        outgoing{w} = idxs(ord);
    end

    faces_v={};
    faces_e={};
 % Traverse all faces (including outer face) in CCW order
    visited = false(nHE, 1);
    for i = 1:nHE
        j=i;
        if visited(i), continue; end
        nodes = [];
        edges = [];
        % Follow the half-edges in CCW order to trace out a face
         while 1
            visited(j) = true;
            he=HE(j,:);
            nodes(end+1) = he(2); %#ok<AGROW>
            edges(end+1) = he(1); %#ok<AGROW>
            % Find twin half-edge (the half-edge going in opposite direction)
            % and step to the previous half-edge in the sorted order (left turn)
            nextVertex = he(3);
            iHE_sorted = outgoing{nextVertex};
            itwin = find(HE(iHE_sorted, 3) == he(2));
            prev = itwin - 1;
            if prev < 1
                prev = length(iHE_sorted);
            end
            j=iHE_sorted(prev);
            % if he == start_he || (visited(he) && he ~= start_he)
            if j == i
                break;
            end
         end
        % Compute signed area to determine face orientation (positive for CCW)
        pts = V(nodes, :);
        A = 0.5 * sum( pts(:,1).*circshift(pts(:,2), -1) - pts(:,2).*circshift(pts(:,1), -1) );
        if A > 1e-10
            faces_v{end+1}=nodes; %#ok<AGROW>
            faces_e{end+1}=edges; %#ok<AGROW>
        end
    end
    faces_v=faces_v';
    faces_e=faces_e';

    numFaces=length(faces_v);

  % Classify edges as outer or inner using face counts
    edge2faces = cell(size(E,1), 1);
    % Count edges
    for fi = 1:numFaces
        faceEdges = faces_e{fi};
        for e = faceEdges
            edge2faces{e}(end+1) = fi;
        end
    end
    counts = cellfun(@numel, edge2faces);
    % Outer edges: appear in only one face (the outer face); Inner edges: appear in two faces
    sides_idx = find(counts == 1);
    creases_idx = find(counts == 2);

    % Classify vertices as outer or inner based on edge classification
    vertexEdges = cell(size(V,1), 1);
    for e = 1:size(E,1)
        v1 = E(e, 1); 
        v2 = E(e, 2);
        vertexEdges{v1}(end+1) = e;
        vertexEdges{v2}(end+1) = e;
    end
    isOuterVertex = false(size(V,1), 1);
    for v = 1:size(V,1)
        % A vertex is outer if any incident edge is an outer edge
        if any(ismember(vertexEdges{v}, sides_idx))
            isOuterVertex(v) = true;
        end
    end
    vertices_outer_idx = find(isOuterVertex);
    vertices_inner_idx = find(~isOuterVertex);

    %  Prepare output coordinate/connectivity lists for outer/inner vertices and edges
    vertices_outer = V(vertices_outer_idx, :);
    vertices_inner = V(vertices_inner_idx, :);
    sides    = E(sides_idx, :);
    creases   = E(creases_idx, :);

end
