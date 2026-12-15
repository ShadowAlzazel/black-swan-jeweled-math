"""Infer repair trees from columns, then solve by certified syndrome joins."""

from pathlib import Path
import sys

from discover_tree import discover_tree, projected_components

AUDIT = Path(__file__).resolve().parent.parent / "3sat-transformation-audit"
sys.path.append(str(AUDIT))
from mixed_repair import add_vector, reduce_vector, set_bits, solve_repair
from nae_repair import compile_cycles


def basis(vectors):
    result = {}
    for vector in vectors:
        add_vector(result,vector)
    return result


def normalized(columns,costs,target):
    supports = [tuple(row) for row in columns]
    costs,target = list(costs),tuple(target)
    if len(supports) != len(costs) or any(type(c) is not int or c<0 for c in costs):
        raise ValueError("each repair needs a nonnegative integer cost")
    if any(type(v) is not int or v<=0 for row in (*supports,target) for v in row):
        raise ValueError("check labels must be positive integers")
    names = sorted({v for row in (*supports,target) for v in row})
    bits = {v:1<<i for i,v in enumerate(names)}

    def encode(row):
        result = 0
        for v in row:
            result ^= bits[v]
        return result

    masks = [encode(row) for row in supports]
    cheapest = {}
    for j,(vector,price) in enumerate(zip(masks,costs)):
        if vector and (vector not in cheapest or price < costs[cheapest[vector]]):
            cheapest[vector] = j
    return names,masks,costs,list(cheapest.items()),encode(target)


def quotient_projection(ordinary):
    """Use a linear normal form whose kernel is the graph repair span."""
    pivots = sorted(basis(ordinary).items(),reverse=True)

    def project(vector):
        for bit,row in pivots:
            if vector>>bit&1:
                vector ^= row
        return vector

    return project


def make_plan(which, entries, projected, demand):
    """Compile a decomposition into a postorder list of certified cuts."""
    full = [row for row,_ in entries]
    tree = discover_tree(full,projected)
    all_columns = (1<<len(entries))-1
    total_rank = len(basis(projected))
    cuts = []

    def visit(node):
        if isinstance(node,int):
            left = right = None
            mask = 1<<node
        else:
            left,lmask = visit(node[0])
            right,rmask = visit(node[1])
            if lmask & rmask:
                raise AssertionError("the tree repeats a repair")
            mask = lmask | rmask
        outside = basis(projected[j] for j in set_bits(all_columns^mask))
        width = len(basis(full[j] for j in set_bits(mask))) - total_rank + len(outside)
        cuts.append((node if left is None else None,left,right,outside,width))
        return len(cuts)-1,mask

    if tree is not None:
        _,mask = visit(tree)
        if mask != all_columns:
            raise AssertionError("the tree must cover all repairs")
    elif entries:
        raise AssertionError("a nonempty instance needs a tree")
    widths = [item[4] for item in cuts]
    root_width = widths[-1] if widths else 0
    join_pairs = sum(1<<(widths[left]+widths[right])
                     for _,left,right,_,_ in cuts if left is not None)
    stats = dict(mode=which,columns=len(full),projected_rank=total_rank,
                 component_sizes=sorted(map(len,projected_components(projected)),reverse=True),
                 peak_width=max(widths,default=0),root_width=root_width,
                 predicted_join_pairs=join_pairs,final_sectors=1<<root_width,
                 cut_width_histogram={w:widths.count(w) for w in sorted(set(widths))})
    return entries,projected,demand,cuts,tree,stats


def run_joins(plan,costs):
    entries,projected,target,cuts,_,summary = plan
    if not cuts:
        return {0:(0,0,0)},1,0
    states = {}
    peak = tried = 0
    for i,(leaf,left,right,outside,width) in enumerate(cuts):
        if leaf is not None:
            vector,index = entries[leaf]
            candidates = ((0,0,0,0),(vector,costs[index],1<<index,projected[leaf]))
        else:
            first = states.pop(left)
            second = states.pop(right)
            tried += len(first)*len(second)
            candidates = ((u^v,c+d,x|y,p^q)
                          for u,(c,x,p) in first.items()
                          for v,(d,y,q) in second.items())
        kept = {}
        for signature,price,taken,shadow in candidates:
            if reduce_vector(target^shadow,outside):
                continue
            record = price,taken,shadow
            if signature not in kept or record<kept[signature]:
                kept[signature] = record
        if len(kept) != 1<<width:
            raise AssertionError("the reached syndrome count differs from the rank proof")
        states[i] = kept
        peak = max(peak,len(kept))
    assert tried == summary["predicted_join_pairs"]
    return states[len(cuts)-1],peak,tried


def solve_tree(columns,costs,target,*,frontier_limit=16,mode="auto"):
    """Discover and certify a repair tree whose leaves are original column indices."""
    if mode not in ("auto","full","deferred"):
        raise ValueError("mode must be auto, full, or deferred")
    if frontier_limit is not None and (type(frontier_limit) is not int or frontier_limit<0):
        raise ValueError("frontier_limit must be nonnegative or None")
    names,masks,costs,repairs,demand = normalized(columns,costs,target)
    if reduce_vector(demand,basis(v for v,_ in repairs)):
        return dict(status="INFEASIBLE",minimum_cost=None,selected_repairs=None,
                    tree=None,candidates={},reason="the target is outside the column span")

    ordinary = [(v,j) for v,j in repairs if v.bit_count()<=2]
    heavy = [(v,j) for v,j in repairs if v.bit_count()>2]
    if mode != "full":
        project = quotient_projection(v for v,_ in ordinary)
    plans = []
    if mode in ("auto","full"):
        plans.append(make_plan("full",repairs,[v for v,_ in repairs],demand))
    if mode in ("auto","deferred"):
        plans.append(make_plan("deferred",heavy,[project(v) for v,_ in heavy],project(demand)))
    chosen = min(plans,key=lambda p:(p[-1]["peak_width"],
                         p[-1]["predicted_join_pairs"]+p[-1]["final_sectors"],
                         p[-1]["mode"]=="deferred"))
    summary = chosen[-1]
    entries,_,_,_,tree,_ = chosen

    def input_tree(node):
        if isinstance(node,int):
            return entries[node][1]
        return input_tree(node[0]),input_tree(node[1])

    result = dict(status="UNKNOWN",minimum_cost=None,selected_repairs=None,
                  mode=summary["mode"],candidates={p[-1]["mode"]:p[-1] for p in plans},
                  tree=input_tree(tree) if tree is not None else None,
                  peak_width=summary["peak_width"],peak_live_states=0,matching_calls=0)
    if frontier_limit is not None and summary["peak_width"]>frontier_limit:
        return dict(result,reason="the smallest discovered width exceeds the cap")

    states,peak,join_pairs = run_joins(chosen,costs)
    best = None

    def support(mask):
        return [names[i] for i in set_bits(mask)]

    edge_columns = [support(v) for v,_ in ordinary]
    edge_costs = [costs[j] for _,j in ordinary]
    for syndrome,(cost,taken,_) in states.items():
        remaining = demand^syndrome
        if summary["mode"]=="deferred" and remaining:
            repaired = solve_repair(edge_columns,edge_costs,support(remaining),frontier_limit=0)
            if repaired["status"]!="OPTIMAL":
                raise AssertionError("the root quotient test promised graph feasibility")
            result["matching_calls"] += 1
            cost += repaired["minimum_cost"]
            for j in repaired["selected_repairs"]:
                taken |= 1<<ordinary[j][1]
        if best is None or (cost,taken)<best:
            best = cost,taken
    price,taken = best
    selected = list(set_bits(taken))
    check = 0
    for j in selected:
        check ^= masks[j]
    if check!=demand or sum(costs[j] for j in selected)!=price:
        raise AssertionError("the reconstructed repair fails the original instance")
    return dict(result,status="OPTIMAL",minimum_cost=price,selected_repairs=selected,
                peak_live_states=peak,join_pairs=join_pairs)


def solve_nae_tree(factors,*,frontier_limit=16,mode="auto"):
    """Apply inferred trees to the previous signed-NAE cycle compiler."""
    factors,names,edges,preferred,weights,constant,forest,columns,target = compile_cycles(factors)
    result = solve_tree(columns,weights,target,frontier_limit=frontier_limit,mode=mode)
    if result["status"]=="UNKNOWN":
        return dict(result,witness=None,minimum_violations=None)
    if result["status"]!="OPTIMAL":
        raise AssertionError("a vertex assignment always lifts to a feasible cycle repair")
    changed = set(result["selected_repairs"])
    witness = {}
    for root in names:
        if root in witness:
            continue
        witness[root] = 0
        stack = [root]
        while stack:
            v = stack.pop()
            for u,j in forest[v]:
                if u not in witness:
                    witness[u] = witness[v]^preferred[j]^int(j in changed)
                    stack.append(u)
    for j,(u,v) in enumerate(edges):
        assert witness[u]^witness[v] == preferred[j]^int(j in changed)
    failures = sum(len({witness[abs(v)]^(v<0) for v in row})==1 for row in factors)
    assert len(factors)+2*failures == constant+result["minimum_cost"]
    return dict(result,status="UNSAT" if failures else "SAT",
                minimum_violations=failures,witness=witness)
