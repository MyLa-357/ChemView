"""Rigid coordination-site matching. All coordinates in Å, all indices zero based."""
from dataclasses import dataclass
from functools import lru_cache
from itertools import permutations
import numpy as np
import gemmi

from chemview_ligand_recognition import METAL_Z
from chemview_tasks import tr


@lru_cache(None)
def radii(z):
    e = gemmi.Element(int(z))
    return float(e.covalent_r or .9), float(e.vdw_r or 1.8)


def points(atoms):
    values = np.asarray(atoms, dtype=float)
    if (values.ndim != 2 or values.shape[1] != 4 or not np.isfinite(values).all()
            or np.any(values[:, 0] < 1) or np.any(values[:, 0] > 118)
            or np.any(values[:, 0] % 1)):
        raise ValueError(tr("结构缺少有效的原子或坐标。", "Invalid atoms or coordinates."))
    return values[:, 1:]


def unit(v):
    size = np.linalg.norm(v)
    if size < 1.e-8:
        raise ValueError(tr("配位方向不确定，请核对供体坐标。", "Undefined direction. Check donor coordinates."))
    return v / size


def rotation(axis, degrees):
    # Rodrigues rotation applied to row vectors.
    x, y, z = unit(axis)
    k = np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])
    a = np.deg2rad(degrees)
    return np.eye(3) - np.sin(a)*k + (1.-np.cos(a))*(k@k)


def align(u, v):
    a, b = unit(u), unit(v)
    cross = np.cross(a, b)
    if np.linalg.norm(cross) < 1.e-8:
        if a @ b > 0:
            return np.eye(3)
        cross = np.cross(a, np.eye(3)[np.argmin(np.abs(a))])
        return rotation(cross, 180.)
    return rotation(cross, np.rad2deg(np.arccos(np.clip(a @ b, -1., 1.))))


def donor_axis(coords, anchor, graph):
    # Orient the ligand using the local valence directions, not a remote heavy substituent.
    neighbours = sorted(graph[anchor])
    local = sum((unit(coords[i]-coords[anchor]) for i in neighbours), np.zeros(3))
    if np.linalg.norm(local) > .18:
        return unit(local)
    if len(neighbours) >= 2:
        a, b = coords[neighbours[:2]] - coords[anchor]
        normal = np.cross(a, b)
        if np.linalg.norm(normal) > .01:
            return unit(normal)
    delta = coords-coords[anchor]
    return unit(delta[np.linalg.norm(delta, axis=1).argmax()]) if len(coords)>1 else np.array([1.,0.,0.])


def contacts(hit, bonds):
    pairs = set()
    for i, j, *_ in bonds:
        if i in hit.metals and j in hit.donors:
            pairs.add((i, j))
        if j in hit.metals and i in hit.donors:
            pairs.add((j, i))
    return tuple(sorted(pairs))


def predicted_length(atoms, pair, ligand, anchor):
    m, d = pair
    old = np.linalg.norm(np.subtract(atoms[m][1:], atoms[d][1:]))
    return float(old + radii(ligand[anchor][0])[0] - radii(atoms[d][0])[0])


def adjacency(atoms, bonds):
    graph = [set() for _ in atoms]
    for i,j,*_ in bonds:
        if 0 <= i < len(atoms) and 0 <= j < len(atoms) and i != j:
            graph[i].add(j)
            graph[j].add(i)
    return graph


def validate_ligand(atoms, bonds):
    xyz = points(atoms)
    graph = adjacency(atoms, bonds)
    seen, todo = {0}, [0]
    while todo:
        for j in graph[todo.pop()] - seen:
            seen.add(j)
            todo.append(j)
    if len(seen) != len(atoms) or any(a[0] in METAL_Z for a in atoms):
        raise ValueError(tr("请选择单个无金属的完整配体片段。", "Choose one connected, metal-free ligand fragment."))
    for start in range(0, len(atoms), 48):
        d2 = np.sum((xyz[start:start+48,None,:]-xyz[None,:,:])**2, axis=-1)
        if np.any(np.triu(d2 < .5**2, k=start+1)):
            raise ValueError(tr("新配体内部有重叠原子。", "Overlapping atoms inside the ligand."))
    return graph


def suggest(atoms, bonds, count, modes=()):
    graph = validate_ligand(atoms, bonds)
    for mode in modes:
        if len(mode) == count and len(set(mode)) == count and all(
                0 <= i < len(atoms) and atoms[i][0] != 1 for i in mode):
            return tuple(mode), True
    # A suggestion only. Avoid saturated N and protonated heteroatoms where possible.
    ranks = {7:0, 8:1, 15:2, 16:3, 34:4, 17:5, 35:5, 53:5, 9:5, 6:8}
    def score(i):
        z = atoms[i][0]
        n = len(graph[i])
        h = sum(atoms[j][0]==1 for j in graph[i])
        rank = ranks.get(z, 9)
        if z == 7 and n >= 3 and h and n != h:
            rank += 3
        if (z == 7 and n >= 4) or (z == 6 and n >= 4):
            rank += 20
        return rank, n, i
    # Do not fill missing sites with arbitrary C–H or saturated atoms.
    options = sorted((i for i,a in enumerate(atoms) if
                      a[0] in ranks and (a[0]!=6 or len(graph[i])<=1)
                      and (a[0]!=7 or len(graph[i])<4)),key=score)
    return tuple(options[:count]), False


@dataclass
class Pose:
    anchors: tuple
    coords: np.ndarray
    targets: np.ndarray
    distances: np.ndarray
    angle: int
    clashes: int
    clearance: float
    mismatch: float
    score: float
    closest: tuple
    tilt: tuple = (0,0)

    @property
    def feasible(self):
        return self.clashes == 0 and self.mismatch <= .35

    def key(self):
        return (not self.feasible, self.clashes, round(self.score, 9), self.anchors, self.angle)


@dataclass
class Fit:
    poses: list
    tested: int
    keep: tuple
    sites: tuple
    anchors: tuple
    lengths: tuple


def search(atoms, removed, sites, incoming, bonds, anchors, lengths=(), extra=0, fixed=None, tilt=(0,0)):
    """Preserve all intra-ligand distances and chirality. No force field or total energy."""
    xyz = points(atoms)
    src = points(incoming)
    graph = validate_ligand(incoming, bonds)
    gone = set(removed)
    sites, anchors = tuple(sites), tuple(anchors)
    k = len(sites)
    if (not k or len(set(anchors)) != k or len(anchors) != k or
            any(i < 0 or i >= len(src) or incoming[i][0] == 1 for i in anchors)):
        raise ValueError(tr("供体数须与配位位点数一致，不能重复或选氢。",
                            "Select one distinct non-H donor per site."))
    if (not gone or any(i < 0 or i >= len(atoms) or atoms[i][0] in METAL_Z for i in gone)
            or any(d not in gone or m in gone or atoms[m][0] not in METAL_Z for m,d in sites)):
        raise ValueError(tr("原配体与金属位点不一致，请重新识别。", "Stale ligand selection. Identify again."))
    keep = tuple(i for i in range(len(atoms)) if i not in gone)
    metals = np.array([xyz[m] for m,d in sites])
    directions = np.array([unit(xyz[d]-xyz[m]) for m,d in sites])
    axes = {i:donor_axis(src,i,graph) for i in anchors}
    # Keep all nearby scaffold atoms, prune only pairs which cannot enter the soft shell.
    core = xyz[list(keep)]
    r1, w1 = np.array([radii(atoms[i][0]) for i in keep]).T
    r2, w2 = np.array([radii(a[0]) for a in incoming]).T
    if len(keep)*len(src) > 4_000_000:
        raise ValueError(tr("片段过大，请先截取分子。", "Select a smaller molecular fragment."))
    hard = .85*(r1[:,None]+r2[None,:])
    soft = .89*(w1[:,None]+w2[None,:])
    all_poses = []
    tested = 0
    for mapping in ([tuple(fixed)] if fixed is not None else
                    permutations(anchors) if 1 < k <= 4 else [anchors]):
        requested = np.asarray(lengths or [predicted_length(atoms,p,incoming,i)
                                           for p,i in zip(sites,mapping)],float)
        scale = np.asarray([radii(atoms[m][0])[0]+radii(incoming[i][0])[0]
                            for (m,_),i in zip(sites,mapping)])
        if (len(requested) != k or not np.isfinite(requested).all() or
                np.any(requested < .60*scale) or np.any(requested > 1.7*scale)):
            if k>1 and fixed is None and k<=4:
                continue
            raise ValueError(tr("请核对目标键长。", "Check target bond lengths."))
        target = metals + directions * requested[:,None]
        a = src[list(mapping)]
        pivot = target.mean(0)
        axis = None
        if k == 1:
            axis = directions[0]
            transform = align(axes[mapping[0]], axis)
        elif k == 2:
            axis = unit(target[1]-target[0])
            transform = align(a[1]-a[0], axis)
        else:
            # Proper Kabsch rotation only, never reflect a chiral ligand.
            u,_,vt = np.linalg.svd((a-a.mean(0)).T @ (target-pivot))
            u[:,-1] *= np.sign(np.linalg.det(u@vt))
            transform = u@vt
        delta = (src-a.mean(0))@transform
        origin = core-pivot
        near = np.abs(np.linalg.norm(origin,axis=1)[:,None]-np.linalg.norm(delta,axis=1)) <= np.maximum(hard,soft)+1.
        for (m,d),i in zip(sites,mapping):
            near[keep.index(m), i] = False
        pi,pj = np.where(near)
        limit, shell = hard[pi,pj], soft[pi,pj]
        dirs = np.array([axes[i] for i in mapping])@transform
        done = {}
        def evaluate(degree,lean=(0,0)):
            nonlocal tested
            degree = int(degree)%360
            key=(degree,lean)
            if key in done:
                return done[key]
            rot = rotation(axis, degree) if axis is not None else np.eye(3)
            if lean[0]:
                side = np.cross(axis,np.eye(3)[np.argmin(abs(axis))])
                rot = rot @ rotation(side@rotation(axis,lean[1]),lean[0])
            pts = delta@rot + pivot
            diff = pts[list(mapping)]-metals
            distance = np.linalg.norm(diff,axis=1)
            mismatch = np.linalg.norm(pts[list(mapping)]-target,axis=1).max()
            direction_cost = np.maximum(0.,1.-np.sum((dirs@rot)*directions,axis=1))
            separation = np.linalg.norm(pts[pj]-core[pi],axis=1)
            gaps = separation-limit
            count = int(np.count_nonzero(gaps<0))
            j = int(np.argmin(gaps)) if len(gaps) else None
            cost = (100.*np.square(gaps.clip(max=0)).sum()
                    + np.square((shell-separation).clip(min=0)).sum()
                    + 12.*np.square(distance-requested).sum()
                    + 10.*mismatch**2 + .8*direction_cost.sum() + .25*(lean[0]/10.)**2)
            pose = Pose(tuple(mapping),pts,requested,distance,degree,count,
                        float(gaps[j]) if j is not None else np.inf, float(mismatch),float(cost),
                        (keep[pi[j]], int(pj[j]), float(separation[j])) if j is not None else (),lean)
            tested += 1
            done[key] = pose
            return pose
        if fixed is not None:
            evaluate(extra,tilt)
        elif axis is None or len(src)==1:
            evaluate(0)
        else:
            for degree in range(0,360,5):
                evaluate(degree)
            for best in sorted(done.values(), key=Pose.key)[:3]:
                for degree in range(best.angle-4,best.angle+5):
                    evaluate(degree)
            # If axial rotation cannot clear the scaffold, tilt about the fixed
            # donor, not the metal. The metal–donor vector stays unchanged.
            if k==1 and not any(p.feasible for p in done.values()):
                seeds=sorted(done.values(),key=Pose.key)
                picks=[]
                for p in seeds:
                    if all(abs((p.angle-a+180)%360-180)>=25 for a in picks):
                        picks.append(p.angle)
                        if len(picks)==8:
                            break
                for angle in picks:
                    for lean in (8,16):
                        for azimuth in range(0,360,45):
                            evaluate(angle,(lean,azimuth))
                for p in sorted(done.values(),key=Pose.key)[:2]:
                    for degree in range(p.angle-5,p.angle+6):
                        evaluate(degree,p.tilt)
        all_poses.extend(done.values())
    if not all_poses:
        raise ValueError(tr("请核对配位位点与金属距离。", "Check coordination sites and distances."))
    choices = []
    for pose in sorted(all_poses,key=Pose.key):
        if all(np.sqrt(np.mean(np.sum((pose.coords-p.coords)**2,axis=1)))>.18 for p in choices):
            choices.append(pose)
            if len(choices) == 5:
                break
    return Fit(choices,tested,keep,sites,anchors,tuple(lengths))


def assembled(atoms, bonds, incoming, incoming_bonds, fit, pose, source):
    """Only carry over intra-fragment bonds and explicitly selected coordination contacts."""
    import chemview_app as cv
    remap = {old:new for new,old in enumerate(fit.keep)}
    offset = len(remap)
    result = [list(atoms[i]) for i in fit.keep]+[[a[0],*pt] for a,pt in zip(incoming,pose.coords.tolist())]
    orders = {}
    def store(i,j,order):
        orders[tuple(sorted((i,j)))] = order[0] if order else 1
    for i,j,*order in bonds:
        if i in remap and j in remap:
            store(remap[i],remap[j],order)
    for i,j,*order in incoming_bonds:
        store(offset+i,offset+j,order)
    for (m,d),i in zip(fit.sites,pose.anchors):
        store(remap[m],offset+i,[])
    sites = ','.join(f'{m+1}-{d+1}' for m,d in fit.sites)
    anchors = ','.join(str(i+1) for i in pose.anchors)
    lengths = ','.join(f'{r:.5f}' for r in pose.distances)
    label = f'Unoptimized | {" ".join(str(source).split())} | original sites {sites} | incoming donors {anchors} | r(A) {lengths} | roll {pose.angle}'
    if pose.tilt[0]:
        label+=f" | tilt {pose.tilt[0]} azimuth {pose.tilt[1]}"
    text = cv.MainWindow.xyz_text(dict(atoms=result,label=label))
    from chemview_ligand_recognition import formula_of
    formula = formula_of(a[0] for a in incoming)
    data = cv.parse_xyz(text,f"Exchange-{formula}.xyz")
    data.update(charge=None,mult=None)
    data['frames'][0].update(atoms=result,energy=None,label=tr("替换配体 · 未优化","Exchange · Unoptimized")+" · "+formula,
                             bonds=[list(p) for p in orders],
                             bond_orders=[[i,j,v] for (i,j),v in orders.items()])
    return data,text
