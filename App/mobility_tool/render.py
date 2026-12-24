"""分子 / 晶体渲染器（球棍模型，带明暗与高光）。

不使用 matplotlib 的 3D 坐标轴，而是自行投影：球体由多层圆盘叠出明暗与高光，键为两色圆柱并带高光条，
所有图元按深度排序后放进一个 PolyCollection（画家算法），支持透视、多种显示样式、背景与 a/b/c 坐标指示。
鼠标交互由调用方连接：rotate(dx, dy)、zoom(f)、pan(dx, dy)、pick(x, y)。
"""
import numpy as np
from matplotlib.collections import PolyCollection
from matplotlib.colors import to_rgb

from .gaussian_io import COVALENT_RADII

JMOL = {"H": "#F2F2F2", "He": "#D9FFFF", "Li": "#CC80FF", "B": "#FFB5B5", "C": "#8E8E8E", "N": "#3050F8",
        "O": "#FF0D0D", "F": "#90E050", "Na": "#AB5CF2", "Mg": "#8AFF00", "Al": "#BFA6A6", "Si": "#F0C8A0",
        "P": "#FF8000", "S": "#FFFF30", "Cl": "#1FF01F", "K": "#8F40D4", "Fe": "#E06633", "Co": "#F090A0",
        "Ni": "#50D050", "Cu": "#C88033", "Zn": "#7D80B0", "Se": "#FFA100", "Br": "#A62929", "Ru": "#248F8F",
        "Rh": "#0A7D8C", "Pd": "#006985", "Ag": "#C0C0C0", "I": "#940094", "Os": "#266696", "Ir": "#175487",
        "Pt": "#D0D0E0", "Au": "#FFD123", "Eu": "#61FFC7", "Tb": "#30FFC7"}
VDW = {"H": 1.20, "B": 1.92, "C": 1.70, "N": 1.55, "O": 1.52, "F": 1.47, "Si": 2.10, "P": 1.80, "S": 1.80,
       "Cl": 1.75, "Se": 1.90, "Br": 1.85, "I": 1.98, "Ir": 2.00, "Pt": 1.75, "Cu": 1.40, "Zn": 1.39, "Au": 1.66}
STYLES = {"球棍": "ballstick", "棍状": "stick", "空间填充": "spacefill", "线框": "wireframe"}
BACKGROUNDS = {"深蓝渐变": ("#102034", "#20445A"), "深灰渐变": ("#14171C", "#3A414B"), "白色": ("#FFFFFF", "#FFFFFF"),
               "浅灰渐变": ("#FFFFFF", "#D5DBE5"), "黑色": ("#000000", "#000000")}
_CIRC = np.stack([np.cos(np.linspace(0, 2 * np.pi, 20, endpoint=False)),
                  np.sin(np.linspace(0, 2 * np.pi, 20, endpoint=False))], 1)
# 球体分层: (半径比例, 向光源偏移, 颜色处理)
# 8 层近似连续的 Phong 明暗：暗色轮廓 → 漫反射 → 镜面高光 (Mercury / VESTA 一类的球体外观)
_LAYERS = [(1.00, 0.00, ("dark", 0.40)), (0.94, 0.03, ("dark", 0.66)), (0.86, 0.07, ("dark", 0.85)),
           (0.75, 0.11, ("mix", 0.0)), (0.60, 0.16, ("white", 0.12)), (0.44, 0.22, ("white", 0.30)),
           (0.27, 0.28, ("white", 0.55)), (0.12, 0.33, ("white", 0.88))]
_LAYERS_BIG = [_LAYERS[i] for i in (0, 2, 4, 6, 7)]
AXIS_COLORS = ("#E5533D", "#3FAF5A", "#3D7BE5")       # a / b / c (晶胞边与坐标指示)
_LIGHT = np.array([-0.7071, 0.7071])


def _shade(rgb, how, k, bg=None):
    """rgb 可为 (3,) 或 (N, 3)，向量化。"""
    rgb = np.asarray(rgb, float)
    if how == "dark":
        return rgb * k
    if how == "white":
        return rgb + (1 - rgb) * k
    return rgb * 0.92


def _gradient(ax, top, bottom, n=96):
    """竖直渐变背景：n 条水平色带组成的多边形集合 (比整幅图像重采样快一个数量级，肉眼看不出分级)。"""
    t, b = np.array(to_rgb(top)), np.array(to_rgb(bottom))
    y = np.linspace(0, 1, n + 1)
    quads = np.stack([np.stack([np.zeros(n), y[:-1]], 1), np.stack([np.ones(n), y[:-1]], 1),
                      np.stack([np.ones(n), y[1:]], 1), np.stack([np.zeros(n), y[1:]], 1)], 1)
    f = (y[:-1] + y[1:]) / 2
    cols = b[None] + f[:, None] * (t - b)[None]
    pc = PolyCollection(quads, facecolors=cols, edgecolors=cols, linewidths=0.6, antialiaseds=False,
                        transform=ax.transAxes, zorder=-10)
    ax.add_collection(pc)
    return pc


def _circle(nv):
    t = np.linspace(0, 2 * np.pi, nv, endpoint=False)
    return np.stack([np.cos(t), np.sin(t)], 1)


def _rot(axis, ang):
    c, s = np.cos(ang), np.sin(ang)
    x, y, z = axis
    return np.array([[c + x * x * (1 - c), x * y * (1 - c) - z * s, x * z * (1 - c) + y * s],
                     [y * x * (1 - c) + z * s, c + y * y * (1 - c), y * z * (1 - c) - x * s],
                     [z * x * (1 - c) - y * s, z * y * (1 - c) + x * s, c + z * z * (1 - c)]])


class MolRenderer:
    def __init__(self, ax):
        self.ax = ax
        self.R = np.eye(3)
        self.zoom = 1.0
        self.pan = np.zeros(2)
        self.smooth_view = False
        self.style = "ballstick"
        self.background = "深蓝渐变"
        self.perspective = True
        self.labels = False
        self.show_h = True
        self.symbols, self.xyz = [], np.zeros((0, 3))
        self.bonds = np.zeros((0, 2), int)
        self.colors = None
        self.lattice, self.cell_range, self.all_cells = None, None, False
        self.center, self.radius = np.zeros(3), 10.0
        self.title = ""
        self.cylinders = []          # 额外圆柱 [(p, q, 半径, 颜色)]，如能量框架
        self.meshes = []             # 等值面网格 [{"verts": (N,3) Å, "faces": (M,3), "color": rgb 或 "face_rgb": (M,3), "alpha": 0.7}]
        self.annotations = []        # 文字标注 [(xyz, 文字, 颜色)]
        self.marks = []              # 测量模式选中的原子序号
        self.contacts = np.zeros((0, 2), int)   # 分子间短接触 (原子序号对)，画成虚线
        self.fog = 0.42
        self.empty_hint = ""         # 没有结构时画在中央的提示
        self.font_scale = 1.0        # 图中文字 (晶胞标签、坐标指示、标注) 的缩放；投稿出图时按图宽调整
        self.labels3d = []           # 带底框的文字标注 [(xyz, 文字, 颜色)]，如二聚体的转移积分
        self.show_triad = True              # 景深雾化：最远处颜色向背景混合的比例 (0 = 关)
        self.mark_label = ""
        self._artists = []
        self._screen = None

    # ---------------- 场景 ----------------
    def set_scene(self, symbols, xyz, colors=None, lattice=None, cell_range=None, all_cells=False, reset=False,
                  bonds=None):
        self.symbols = list(symbols)
        self.xyz = np.asarray(xyz, float).reshape(-1, 3)
        if bonds is None:
            from .viewer import bonds_for
            bonds = bonds_for(self.symbols, self.xyz)
        self.bonds = np.asarray(bonds, int).reshape(-1, 2)
        self.colors = colors
        self.lattice = None if lattice is None else np.asarray(lattice, float)
        self.cell_range, self.all_cells = cell_range, all_cells
        pts = [self.xyz] if len(self.xyz) else []
        for p, q, _ in self._cell_segments():
            pts.append(np.array([p, q]))
        allp = np.vstack(pts) if pts else np.zeros((1, 3))
        if reset or not hasattr(self, "_has_view"):
            self.center = (allp.min(0) + allp.max(0)) / 2
            self.radius = max(np.linalg.norm(allp - self.center, axis=1).max(), 3.0) + 1.5
            self.zoom, self.pan = 1.0, np.zeros(2)
            self._has_view = True

    def _cell_segments(self):
        if self.lattice is None:
            return []
        lat = self.lattice
        rng = self.cell_range or ((0, 1), (0, 1), (0, 1))
        segs = []

        def box(origin, vecs, tag):
            corners = {(i, j, k): origin + i * vecs[0] + j * vecs[1] + k * vecs[2]
                       for i in (0, 1) for j in (0, 1) for k in (0, 1)}
            for a in corners:
                for d in range(3):
                    if a[d] == 0:
                        b = list(a)
                        b[d] = 1
                        t = f"axis{d}" if (tag == "outer" and a == (0, 0, 0)) else tag
                        segs.append((corners[a], corners[tuple(b)], t))
        if self.all_cells:
            for i in range(*rng[0]):
                for j in range(*rng[1]):
                    for k in range(*rng[2]):
                        box(np.array([i, j, k]) @ lat, lat, "inner")
        span = lat * np.array([r[1] - r[0] for r in rng])[:, None]
        box(np.array([r[0] for r in rng]) @ lat, span, "outer")
        return segs

    # ---------------- 相机 ----------------
    def rotate(self, dx, dy, speed=0.01):
        ang = np.hypot(dx, dy) * speed
        if ang == 0:
            return
        axis = np.array([-dy, dx, 0.0]) / np.hypot(dx, dy)     # 屏幕坐标中的转轴
        self.R = _rot(axis, ang) @ self.R

    def view_along(self, vec, up=None):
        """沿某方向观察 (vec 指向观察者)。"""
        z = np.array(vec, float)            # 复制：传入的可能是晶格矢量本身，不能原地归一化
        z = z / np.linalg.norm(z)
        up = np.array([0, 0, 1.0]) if up is None else np.array(up, float)
        up = up / max(np.linalg.norm(up), 1e-12)
        if abs(up @ z) > 0.95:                       # 向上方向与视线平行：换一个参考方向
            up = np.array([0, 1.0, 0]) if abs(z[1]) < 0.95 else np.array([1.0, 0, 0])
        x = np.cross(up, z)
        x = x / np.linalg.norm(x)
        y = np.cross(z, x)
        self.R = np.array([x, y, z])
        self.zoom, self.pan = 1.0, np.zeros(2)

    def reset(self):
        self.R = np.eye(3)
        self.zoom, self.pan = 1.0, np.zeros(2)

    def project(self, pts):
        p = (np.asarray(pts) - self.center) @ self.R.T
        if self.perspective:
            d = 6 * self.radius
            s = d / np.maximum(d - p[:, 2], 1e-3)
        else:
            s = np.ones(len(p))
        return p[:, :2] * s[:, None], p[:, 2], s

    # ---------------- 半径与颜色 ----------------
    def _radii(self):
        if self.style == "spacefill":
            return np.array([VDW.get(e, 1.8) for e in self.symbols])
        if self.style == "stick":
            return np.full(len(self.symbols), 0.16)
        if self.style == "wireframe":
            return np.full(len(self.symbols), 0.05)
        return np.array([0.21 * VDW.get(e, 1.8) + 0.03 for e in self.symbols])

    def _bond_radius(self):
        return {"ballstick": 0.10, "stick": 0.16, "spacefill": 0.0, "wireframe": 0.035}[self.style]

    def fit(self, margin=0.84):
        """按当前视角把全部原子与晶胞放满视野 (旋转后屏幕上的包围盒，而不是三维包围球)。"""
        pts = [self.xyz] if len(self.xyz) else []
        for p, q, _ in self._cell_segments():
            pts.append(np.array([p, q]))
        for mesh in self.meshes:                          # 表面也要放进视野
            pts.append(np.asarray(mesh["verts"], float)[::7])
        if not pts:
            return
        allp = np.vstack(pts)
        scr, _, _ = self.project(allp)
        lo, hi = scr.min(0), scr.max(0)
        half = (hi - lo) / 2 + 0.6
        fig = self.ax.figure
        w_in, h_in = fig.get_size_inches()
        bb = self.ax.get_position()
        asp = (w_in * bb.width) / max(h_in * bb.height, 1e-6)
        self.zoom = margin * self.radius / max(half[1], half[0] / asp, 1.0)
        self.pan = (lo + hi) / 2

    def _fog_mix(self, depth):
        """各原子的雾化比例 (近 0，远 fog) 与背景色。"""
        top, bottom = BACKGROUNDS.get(self.background, ("#FFFFFF", "#FFFFFF"))
        bgc = (np.array(to_rgb(top)) + np.array(to_rgb(bottom))) / 2
        if not self.fog or len(depth) < 2 or np.ptp(depth) < 1e-6:
            return np.zeros(len(depth)), bgc
        t = (depth.max() - depth) / np.ptp(depth)
        return self.fog * t ** 1.3, bgc

    def _atom_rgb(self):
        if self.colors is not None:
            return np.array([to_rgb(c) for c in self.colors])
        return np.array([to_rgb(JMOL.get(e, "#FF1493")) for e in self.symbols])

    # ---------------- 拖动时的快速预览 ----------------
    def draw_preview(self):
        """旋转 / 平移时的轻量绘制：原子为圆形标记 (一个散点集合)、键为线段集合，只更新数据不新建图元；
        比完整绘制快约 10 倍。松开鼠标后调用 draw() 恢复完整的光照效果。"""
        from matplotlib.collections import LineCollection
        ax = self.ax
        pv = getattr(self, "_preview", None)
        if pv is None:
            for a in self._artists:
                try:
                    a.remove()
                except Exception:  # noqa: BLE001
                    pass
            self._artists = []
            top, bottom = BACKGROUNDS.get(self.background, ("#FFFFFF", "#FFFFFF"))
            bg = _gradient(ax, top, bottom)
            lc = LineCollection([], zorder=1, capstyle="round")
            ax.add_collection(lc)
            sc_ = ax.scatter([], [], s=[], zorder=2, linewidths=0)
            ax.set_axis_off()
            wire = LineCollection([], zorder=0, colors="#8097AC", linewidths=.75)
            ax.add_collection(wire)
            pv = self._preview = {"wire": wire, "bg": bg, "lc": lc, "sc": sc_, "dark": np.mean(to_rgb(top)) < 0.5}
        n = len(self.symbols)
        fig = ax.figure
        w_in, h_in = fig.get_size_inches()
        bb = ax.get_position()
        asp = (w_in * bb.width) / max(h_in * bb.height, 1e-6)
        L = self.radius / self.zoom
        ax.set_xlim(self.pan[0] - L * asp, self.pan[0] + L * asp)
        ax.set_ylim(self.pan[1] - L, self.pan[1] + L)
        lines = self._cell_segments()
        if lines:
            coords = np.asarray([[p,q] for p,q,_ in lines]).reshape(-1,3)
            pv["wire"].set_segments(self.project(coords)[0].reshape(-1,2,2))
        else:
            pv["wire"].set_segments([])
        if not n:
            return
        vis = np.array([self.show_h or e != "H" for e in self.symbols], bool)
        scr, depth, sc = self.project(self.xyz)
        pt_per_unit = (w_in * bb.width * 72.0) / (2 * L * asp)            # 数据单位 (Å) → 磅
        rad = self._radii() * sc
        idx = np.where(vis)[0]
        idx = idx[np.argsort(depth[idx])]                                   # 远的先画
        rgb = self._atom_rgb()[idx]
        dz = depth[idx]
        cue = 0.85 + 0.15 * (dz - dz.min()) / max(np.ptp(dz), 1e-6) if len(dz) else dz
        sc_ = pv["sc"]
        # Keep all highlights behind nearer atoms by interleaving layers per atom.
        layers = np.array([[1,0,.68,0],[.89,.07,.97,.02],[.60,.16,.86,.18],[.19,.33,.35,.65]])
        if len(idx) > 1800:
            layers = np.array([[1,0,.93,.05],[.38,.23,.62,.38]])
        size, shift, gain, white = layers.T
        offset = rad[idx,None,None]*shift[None,:,None]*[-1,1]
        sc_.set_offsets((scr[idx,None,:]+offset).reshape(-1,2))
        sc_.set_sizes(((2*rad[idx,None]*pt_per_unit*size)**2).ravel())
        faces = (rgb*cue[:,None])[:,None,:]*gain[None,:,None]+white[None,:,None]
        sc_.set_facecolors(np.clip(faces.reshape(-1,3),0,1))
        rb = self._bond_radius()
        lc = pv["lc"]
        if rb > 0 and len(self.bonds):
            b = self.bonds[vis[self.bonds[:, 0]] & vis[self.bonds[:, 1]]]
            lc.set_segments(np.stack([scr[b[:, 0]], scr[b[:, 1]]], 1))
            lc.set_linewidths(max(0.8, 2 * rb * float(np.mean(sc)) * pt_per_unit))
            lc.set_color("#C8CFDA" if pv["dark"] else "#6B7280")
        else:
            lc.set_segments([])
        self._screen = (scr, depth, rad, vis)

    def _drop_preview(self):
        pv = getattr(self, "_preview", None)
        if pv:
            for k in ("bg", "lc", "sc", "wire"):
                try:
                    pv[k].remove()
                except Exception:  # noqa: BLE001
                    pass
        self._preview = None

    # ---------------- 绘制 ----------------
    def draw(self, fast=False):
        if fast and not self.meshes and not self.cylinders:
            return self.draw_preview()             # 拖动 / 滚轮时的快速预览
        ax = self.ax
        self._drop_preview()
        for a in self._artists:
            try:
                a.remove()
            except Exception:  # noqa: BLE001
                pass
        self._artists = []
        top, bottom = BACKGROUNDS.get(self.background, ("#FFFFFF", "#FFFFFF"))
        dark = np.mean(to_rgb(top)) < 0.5
        self._artists.append(_gradient(ax, top, bottom))
        ax.set_axis_off()
        n = len(self.symbols)
        vis = np.array([self.show_h or e != "H" for e in self.symbols], bool) if n else np.zeros(0, bool)
        scr, depth, sc = self.project(self.xyz) if n else (np.zeros((0, 2)), np.zeros(0), np.zeros(0))
        rad = self._radii() * sc if n else np.zeros(0)
        rgb = self._atom_rgb() if n else np.zeros((0, 3))
        if n and not fast:
            fm, bgc = self._fog_mix(depth)
            rgb = rgb * (1 - fm[:, None]) + bgc[None] * fm[:, None]
        self._screen = (scr, depth, rad, vis)
        polys, cols, keys = [], [], []
        item = 0
        big = int(vis.sum()) > 1500
        layers = _LAYERS[3:4] if fast else (_LAYERS_BIG if big else _LAYERS)
        nv = 10 if fast else (14 if big else 20)
        circ = _circle(nv)
        # 原子
        idx = np.where(vis)[0]
        smooth = (self.smooth_view and not fast and not self.meshes and not self.cylinders
                  and 0 < len(idx) <= 3000 and ax.bbox.width > 10 and ax.bbox.height > 10
                  and ax.bbox.width / ax.bbox.height > .10)
        if smooth:
            from .studio import viewport
            self._artists.append(viewport(self,scr,depth,sc,rad,rgb,vis,ax.bbox.width/ax.bbox.height))
        else:
            for li, (rf, off, (how, k)) in enumerate(layers):
                c = _shade(rgb[idx], how, k) if len(idx) else np.zeros((0, 3))
                ctr = scr[idx] + (_LIGHT * off)[None] * rad[idx, None]
                polys.append(ctr[:, None, :] + circ[None] * (rad[idx] * rf)[:, None, None])
                cols.append(np.clip(c, 0, 1))
                keys.append(np.stack([depth[idx], item + np.arange(len(idx)), np.full(len(idx), li)], 1))
            item += n
            # 键 (两半，各两层: 主体 + 高光条)
            rb = self._bond_radius()
            if rb > 0 and len(self.bonds):
                b = self.bonds[vis[self.bonds[:, 0]] & vis[self.bonds[:, 1]]]
                for half in (0, 1):
                    i, j = (b[:, 0], b[:, 1]) if half == 0 else (b[:, 1], b[:, 0])
                    p0, p1 = scr[i], (scr[i] + scr[j]) / 2
                    d = p1 - p0
                    ln = np.linalg.norm(d, axis=1)
                    ok = ln > 1e-6
                    i, j, p0, p1, d, ln = i[ok], j[ok], p0[ok], p1[ok], d[ok], ln[ok]
                    nrm = np.stack([-d[:, 1], d[:, 0]], 1) / ln[:, None]
                    w = rb * (sc[i] + sc[j]) / 2
                    z = (depth[i] * 0.75 + depth[j] * 0.25) - 1e-3
                    strips = [(1.0, 0.0, "dark", 0.62), (0.72, 0.12, "dark", 0.90), (0.30, 0.34, "white", 0.38)]
                    for li, (wf, sh, how, k) in enumerate(strips[:1] if fast else strips):
                        sgn = np.sign((nrm * _LIGHT).sum(1))
                        o = nrm * (sgn * sh * w)[:, None]
                        ww = (w * wf)[:, None]
                        quad = np.stack([p0 + o + nrm * ww, p1 + o + nrm * ww, p1 + o - nrm * ww, p0 + o - nrm * ww], 1)
                        polys.append(np.concatenate([quad, np.repeat(quad[:, -1:], nv - 4, 1)], 1))
                        cols.append(np.clip(_shade(rgb[i], how, k), 0, 1) if len(i) else np.zeros((0, 3)))
                        keys.append(np.stack([z, item + np.arange(len(i)), np.full(len(i), li)], 1))
                    item += len(i)
        # 额外圆柱 (能量框架等)
        if self.cylinders:
            P = np.array([c[0] for c in self.cylinders], float)
            Q = np.array([c[1] for c in self.cylinders], float)
            Rr = np.array([c[2] for c in self.cylinders], float)
            Cc = np.array([to_rgb(c[3]) for c in self.cylinders])
            sp, zp, sps = self.project(P)
            sq, zq, sqs = self.project(Q)
            d = sq - sp
            ln = np.maximum(np.linalg.norm(d, axis=1), 1e-9)
            nrm = np.stack([-d[:, 1], d[:, 0]], 1) / ln[:, None]
            w = Rr * (sps + sqs) / 2
            sgn = np.sign((nrm * _LIGHT).sum(1))
            for li, (wf, sh, how, k) in enumerate([(1.0, 0.0, "dark", 0.85), (0.35, 0.33, "white", 0.4)][:1 if fast else 2]):
                o = nrm * (sgn * sh * w)[:, None]
                ww = (w * wf)[:, None]
                quad = np.stack([sp + o + nrm * ww, sq + o + nrm * ww, sq + o - nrm * ww, sp + o - nrm * ww], 1)
                polys.append(np.concatenate([quad, np.repeat(quad[:, -1:], nv - 4, 1)], 1))
                cols.append(np.clip(_shade(Cc, how, k), 0, 1))
                keys.append(np.stack([(zp + zq) / 2, item + np.arange(len(P)), np.full(len(P), li)], 1))
            item += len(P)
        # 等值面网格 (按面深度与原子、键一起排序；双面 Lambert 明暗)
        for mesh in self.meshes:
            V = np.asarray(mesh["verts"], float)
            Fc = np.asarray(mesh["faces"], int)
            if not len(Fc):
                continue
            sel = np.arange(len(Fc))
            if fast and len(Fc) > 4000:
                sel = sel[::max(2, len(Fc) // 4000)]
            Fc = Fc[sel]
            sv, zv, _ = self.project(V)
            cam = (V - self.center) @ self.R.T
            base = np.asarray(mesh["face_rgb"], float)[sel] if "face_rgb" in mesh else \
                np.tile(np.array(to_rgb(mesh.get("color", "#4A90D9"))), (len(Fc), 1))
            if mesh.get("vnormals") is not None:
                # smooth shading: Blinn–Phong at the vertices (normals from the field gradient), averaged per face
                n_v = np.asarray(mesh["vnormals"], float) @ self.R.T
                n_v /= np.maximum(np.linalg.norm(n_v, axis=1, keepdims=True), 1e-12)
                n_v *= np.where(n_v[:, 2:3] < 0, -1.0, 1.0)            # two-sided: face the viewer
                key = np.array([-0.40, 0.55, 0.73])
                fill = np.array([0.55, -0.25, 0.80])
                key, fill = key / np.linalg.norm(key), fill / np.linalg.norm(fill)
                half = key + np.array([0.0, 0.0, 1.0])
                half /= np.linalg.norm(half)
                dif = 0.62 * np.clip(n_v @ key, 0, None) + 0.18 * np.clip(n_v @ fill, 0, None)
                spec = float(mesh.get("specular", 0.35)) * np.clip(n_v @ half, 0, None) ** 40
                rim = 0.10 * (1 - np.abs(n_v[:, 2])) ** 3
                amb = 0.30
                lv = amb + dif
                shade = lv[Fc].mean(1)
                hl = (spec + rim)[Fc].mean(1)
                rgb = np.clip(base * shade[:, None] + hl[:, None], 0, 1)
            else:
                tri3 = cam[Fc]
                nrm = np.cross(tri3[:, 1] - tri3[:, 0], tri3[:, 2] - tri3[:, 0])
                nrm /= np.maximum(np.linalg.norm(nrm, axis=1, keepdims=True), 1e-12)
                light = np.array([-0.35, 0.45, 0.82])
                shade = 0.38 + 0.62 * np.abs(nrm @ (light / np.linalg.norm(light)))
                rgb = np.clip(base * shade[:, None] + 0.12 * shade[:, None] ** 8, 0, 1)
            a = float(mesh.get("alpha", 0.75))
            tri = sv[Fc]
            polys.append(np.concatenate([tri, np.repeat(tri[:, -1:], nv - 3, 1)], 1))
            cols.append(np.hstack([rgb, np.full((len(Fc), 1), a)]))
            keys.append(np.stack([zv[Fc].mean(1), item + np.arange(len(Fc)), np.zeros(len(Fc))], 1))
            item += len(Fc)
        # 分子间短接触 (虚线：每条分成若干短段)
        if len(self.contacts) and n and not fast:
            cc = np.asarray(self.contacts, int)
            cc = cc[vis[cc[:, 0]] & vis[cc[:, 1]]]
            if len(cc):
                ndash = 6
                t0 = np.arange(ndash) / ndash
                t1 = t0 + 0.55 / ndash
                A3, B3 = self.xyz[cc[:, 0]], self.xyz[cc[:, 1]]
                P3 = (A3[:, None] + (B3 - A3)[:, None] * t0[None, :, None]).reshape(-1, 3)
                Q3 = (A3[:, None] + (B3 - A3)[:, None] * t1[None, :, None]).reshape(-1, 3)
                sp, zp, sps = self.project(P3)
                sq, zq, sqs = self.project(Q3)
                d = sq - sp
                ln = np.maximum(np.linalg.norm(d, axis=1), 1e-9)
                nrm = np.stack([-d[:, 1], d[:, 0]], 1) / ln[:, None]
                w = 0.045 * (sps + sqs) / 2
                quad = np.stack([sp + nrm * w[:, None], sq + nrm * w[:, None], sq - nrm * w[:, None],
                                 sp - nrm * w[:, None]], 1)
                polys.append(np.concatenate([quad, np.repeat(quad[:, -1:], nv - 4, 1)], 1))
                ccol = np.array(to_rgb("#4FD1FF" if dark else "#0B6FB8"))
                cols.append(np.tile(ccol, (len(quad), 1)))
                keys.append(np.stack([(zp + zq) / 2 + 0.05, item + np.arange(len(quad)), np.zeros(len(quad))], 1))
                item += len(quad)
        # 晶胞边框 (从原点出发的三条边按 a / b / c 着色)
        segs = self._cell_segments()
        if segs:
            line_rgb = np.array(to_rgb("#DCE3EE" if dark else "#2A2F38"))
            inner_rgb = line_rgb * 0.6 + np.array(to_rgb(bottom)) * 0.4
            P = np.array([s[0] for s in segs])
            Q = np.array([s[1] for s in segs])
            outer = np.array([s[2] != "inner" for s in segs])
            sp, zp, sp_s = self.project(P)
            sq, zq, sq_s = self.project(Q)
            d = sq - sp
            ln = np.maximum(np.linalg.norm(d, axis=1), 1e-9)
            nrm = np.stack([-d[:, 1], d[:, 0]], 1) / ln[:, None]
            w = np.where(outer, 0.032, 0.018) * (sp_s + sq_s) / 2
            quad = np.stack([sp + nrm * w[:, None], sq + nrm * w[:, None], sq - nrm * w[:, None],
                             sp - nrm * w[:, None]], 1)
            polys.append(np.concatenate([quad, np.repeat(quad[:, -1:], nv - 4, 1)], 1))
            sc_rgb = np.where(outer[:, None], line_rgb, inner_rgb)
            axis_end = {}
            for k_, s_ in enumerate(segs):
                if s_[2].startswith("axis"):
                    a_ = int(s_[2][4:])
                    sc_rgb[k_] = to_rgb(AXIS_COLORS[a_])
                    w[k_] *= 1.5
                    axis_end[a_] = (sp[k_], sq[k_])
            quad = np.stack([sp + nrm * w[:, None], sq + nrm * w[:, None], sq - nrm * w[:, None],
                             sp - nrm * w[:, None]], 1)
            polys[-1] = np.concatenate([quad, np.repeat(quad[:, -1:], nv - 4, 1)], 1)
            cols.append(sc_rgb)
            keys.append(np.stack([(zp + zq) / 2, item + np.arange(len(segs)), np.zeros(len(segs))], 1))
            self._cell_labels = axis_end
        if polys:
            P = np.concatenate(polys)
            C = np.concatenate([c if c.shape[1] == 4 else np.hstack([c, np.ones((len(c), 1))]) for c in cols])
            K = np.concatenate(keys)
            order = np.lexsort((K[:, 2], K[:, 1], K[:, 0]))
            pc = PolyCollection(P[order], facecolors=C[order], edgecolors=C[order], linewidths=0.3, antialiaseds=True,
                                zorder=2)                         # 描边同色，消除三角面之间的接缝
            ax.add_collection(pc)
            self._artists.append(pc)
        # 视野
        fig = ax.figure
        w_in, h_in = fig.get_size_inches()
        bb = ax.get_position()
        asp = (w_in * bb.width) / max(h_in * bb.height, 1e-6)
        L = self.radius / self.zoom
        ax.set_xlim(self.pan[0] - L * asp, self.pan[0] + L * asp)
        ax.set_ylim(self.pan[1] - L, self.pan[1] + L)
        # 视野已按窗口宽高比设定 (x、y 同一比例)；不再 set_aspect("equal", "datalim")，它与固定范围冲突并打印警告
        # 晶胞原点 O 与 a / b / c 标签
        if segs and getattr(self, "_cell_labels", None) and not fast:
            L_ = self.radius / self.zoom
            for a_, (p0, p1) in self._cell_labels.items():
                dvec = p1 - p0
                if np.linalg.norm(dvec) < 0.12 * L_:            # 这条轴几乎正对观察者：不标，免得与 O 重叠
                    continue
                u = dvec / max(np.linalg.norm(dvec), 1e-9)
                self._artists.append(ax.text(*(p1 + u * 0.035 * L_), "abc"[a_], color=AXIS_COLORS[a_],
                                             fontsize=11 * self.font_scale, fontweight="bold", fontstyle="italic", ha="center",
                                             va="center", zorder=6))
            o = next(iter(self._cell_labels.values()))[0]
            self._artists.append(ax.text(o[0] - 0.03 * L_, o[1] - 0.03 * L_, "O", color="#DCE3EE" if dark else "#2A2F38",
                                         fontsize=10 * self.font_scale, fontweight="bold", ha="center", va="center", zorder=6))
        # 原子编号
        if self.labels and n and not fast:
            front = np.argsort(-depth)[:300]
            tc = "#FFFFFF" if dark else "#111111"
            for k in front:
                if vis[k]:
                    self._artists.append(ax.text(scr[k, 0], scr[k, 1], f"{self.symbols[k]}{k + 1}", fontsize=7 * self.font_scale,
                                                 color=tc, ha="center", va="center", zorder=5))
        # 文字标注 (表面极值、键级等)
        for xyz, text, color in self.annotations:
            sp_, zp_, _ = self.project(np.asarray(xyz, float)[None])
            self._artists.append(ax.scatter([sp_[0, 0]], [sp_[0, 1]], s=18, color=color, edgecolors="white",
                                            linewidths=0.6, zorder=9))
            self._artists.append(ax.text(sp_[0, 0], sp_[0, 1], " " + text, color=color, fontsize=8 * self.font_scale, zorder=10,
                                         ha="left", va="bottom", fontweight="bold"))
        # 带底框的标注 (二聚体 J 等)
        for xyz, text, color in self.labels3d:
            sp_, _, _ = self.project(np.asarray(xyz, float)[None])
            self._artists.append(ax.text(sp_[0, 0], sp_[0, 1], text, color=color, fontsize=8 * self.font_scale,
                                         zorder=11, ha="center", va="center", fontweight="bold",
                                         bbox=dict(boxstyle="round,pad=0.25", fc="#FFFFFF" if dark else "#FFFFFF",
                                                   ec=color, lw=0.8, alpha=0.9)))
        # 测量标注
        if self.marks and n:
            mk = [k for k in self.marks if k < n]
            hl = "#FFD54F"
            for k in mk:
                self._artists.append(ax.add_patch(__import__("matplotlib.patches", fromlist=["Circle"]).Circle(
                    scr[k], rad[k] * 1.35 + 0.05, fill=False, ec=hl, lw=2.2, zorder=8)))
            if len(mk) > 1:
                xy = scr[mk]
                self._artists += ax.plot(xy[:, 0], xy[:, 1], ls="--", color=hl, lw=1.8, zorder=8)
                if self.mark_label:
                    mid = xy[-2:].mean(0)
                    self._artists.append(ax.text(mid[0], mid[1], " " + self.mark_label, color=hl, fontsize=11 * self.font_scale,
                                                 fontweight="bold", zorder=9, ha="left", va="bottom"))
        if getattr(self, "show_triad", True) and (n or self.lattice is not None):
            self._draw_triad(dark)
        if not n and self.lattice is None and self.empty_hint:
            ink, mint = ("#F2F8FF","#5DE0D3") if dark else ("#16354C","#007976")
            scale = min(1.25, ax.bbox.height/490, ax.bbox.width/560)
            ang = np.arange(7)*np.pi/3 + np.pi/6
            for j in (-1,1):
                x = .5 + .052*(np.cos(ang)+j*.8660254)/asp
                y = .69 + .052*np.sin(ang)
                self._artists.extend(ax.plot(x,y,transform=ax.transAxes,color=mint if j==1 else ink,
                    lw=2*scale,marker="o",ms=5*scale,zorder=6))
            for y, label, size, col in ((.54,"Mobilis",32,ink),(.455,"M O L E C U L A R    S T U D I O",9,mint),
                    (.32,self.empty_hint,11,"#C6DCE8" if dark else "#47637A")):
                self._artists.append(ax.text(.5,y,label,transform=ax.transAxes,ha="center",va="center",
                    fontsize=size*scale*self.font_scale,weight="bold" if size==32 else "normal",
                    linespacing=2,color=col,zorder=6))
        if self.title:
            self._artists.append(ax.text(0.5, 0.97, self.title, transform=ax.transAxes, ha="center", va="top",
                                         fontsize=10 * self.font_scale, color="#FFFFFF" if dark else "#1F2937", zorder=6))

    def _draw_triad(self, dark):
        """左下角的 a/b/c (或 x/y/z) 指示：屏幕上等长 (按窗口宽高比校正)；几乎正对观察者的轴画成 ⊙ / ⊗，
        标签放在原点旁，避免与其它轴的标签重叠。"""
        ax = self.ax
        fs = self.font_scale
        fig = ax.figure
        w_in, h_in = fig.get_size_inches()
        bb = ax.get_position()
        k = (h_in * bb.height) / max(w_in * bb.width, 1e-6)          # y 分数 → x 分数
        o = np.array([0.075 * max(k, 0.4) + 0.02, 0.10])
        L = 0.065
        if self.lattice is not None:
            vecs, labs = self.lattice, ["a", "b", "c"]
        else:
            vecs, labs = np.eye(3), ["x", "y", "z"]
        cols = ["#E53935", "#43A047", "#1E88E5"]
        n_end = 0
        for v, lab, c in zip(vecs, labs, cols):
            u = (v / np.linalg.norm(v)) @ self.R.T
            d = np.array([u[0] * k, u[1]]) * L
            if np.hypot(u[0], u[1]) < 0.3:                          # 沿视线：⊙ 指向观察者，⊗ 背离
                self._artists.append(ax.text(*o, "⊙" if u[2] > 0 else "⊗", transform=ax.transAxes, color=c,
                                             fontsize=10 * fs, ha="center", va="center", zorder=8))
                pos = o + np.array([0.022 * k + 0.012, -0.03 - 0.03 * n_end])
                n_end += 1
                self._artists.append(ax.text(*pos, lab, transform=ax.transAxes, color=c, fontsize=11 * fs,
                                             fontweight="bold", ha="left", va="center", zorder=7))
                continue
            self._artists.append(ax.annotate("", xy=o + d, xytext=o, xycoords="axes fraction",
                                             arrowprops=dict(arrowstyle="-|>", color=c, lw=2.0 * fs,
                                                             mutation_scale=14 * fs), zorder=7))
            self._artists.append(ax.text(*(o + d * 1.3), lab, transform=ax.transAxes, color=c,
                                         fontsize=11 * fs, fontweight="bold", ha="center", va="center", zorder=7))

    # ---------------- 拾取 ----------------
    def pick(self, x, y):
        if self._screen is None or x is None:
            return None
        scr, depth, rad, vis = self._screen
        if not len(scr):
            return None
        d = np.hypot(scr[:, 0] - x, scr[:, 1] - y)
        hit = np.where((d <= np.maximum(rad, 0.25)) & vis)[0]
        if not len(hit):
            return None
        return int(hit[np.argmax(depth[hit])])

    def export(self, path, width_in=3.35, dpi=300, background="白色", perspective=False, fog=0.22,
               font_scale=None, triad=True, aspect=None):
        """投稿出图：在独立的 Agg 图上按当前视角重画 (不改动屏幕上的显示)。width_in：图宽 (英寸，单栏 3.35、双栏 7.0)；
        高度按当前窗口的宽高比 (或 aspect = 高/宽)。白底、正交投影、轻度景深；文字按图宽缩放到 6–8 pt。"""
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        from matplotlib.figure import Figure
        fig0 = self.ax.figure
        w0, h0 = fig0.get_size_inches()
        bb = self.ax.get_position()
        asp = aspect or (h0 * bb.height) / max(w0 * bb.width, 1e-6)
        fig = Figure(figsize=(width_in, width_in * asp), dpi=dpi)
        FigureCanvasAgg(fig)
        ax = fig.add_axes([0, 0, 1, 1])
        r = MolRenderer(ax)
        skip = {"ax", "_artists", "_screen", "_preview"}
        for k, v in self.__dict__.items():
            if k not in skip:
                setattr(r, k, v)
        r._preview = None
        r.smooth_view = False
        r.background = background or self.background
        if perspective is not None:
            r.perspective = perspective
        if fog is not None:
            r.fog = fog
        r.show_triad = triad
        r.font_scale = font_scale if font_scale is not None else 0.45 + 0.4 * min(width_in / 7.0, 1.0)
        r.empty_hint = ""
        r.draw()
        top, _ = BACKGROUNDS.get(r.background, ("#FFFFFF", "#FFFFFF"))
        fig.savefig(path, dpi=dpi, facecolor=top)
        return path

    def save(self, path, dpi=300):
        self.ax.figure.savefig(path, dpi=dpi, bbox_inches="tight", pad_inches=0)
