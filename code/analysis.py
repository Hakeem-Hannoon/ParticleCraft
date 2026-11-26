"""Portable analysis of verified events and saved particle coordinates (standard library)."""
import csv
import json
import math
from pathlib import Path
import cpc


def eigenvalues(matrix):
    """Symmetric Jacobi rotations; descending eigenvalues of a small shape tensor."""
    a = [row[:] for row in matrix]
    d = len(a)
    scale = max(sum(abs(x) for x in row) for row in a)
    if scale == 0:
        return [0.0]*d
    for _ in range(100*d*d):
        p, q = max(((i, j) for i in range(d) for j in range(i+1, d)),
                   key=lambda ij: abs(a[ij[0]][ij[1]]))
        if abs(a[p][q]) <= 1e-14*scale:
            return sorted((max(0.0, a[i][i]) for i in range(d)), reverse=True)
        angle = .5*math.atan2(2*a[p][q], a[q][q]-a[p][p])
        co, si = math.cos(angle), math.sin(angle)
        app, aqq, apq = a[p][p], a[q][q], a[p][q]
        for i in range(d):
            if i not in (p, q):
                aip, aiq = a[i][p], a[i][q]
                a[i][p] = a[p][i] = co*aip-si*aiq
                a[i][q] = a[q][i] = si*aip+co*aiq
        a[p][p] = co*co*app-2*si*co*apq+si*si*aqq
        a[q][q] = si*si*app+2*si*co*apq+co*co*aqq
        a[p][q] = a[q][p] = 0.0
    raise ArithmeticError("Shape eigenvalues did not converge.")


def shape(flat, k, d):
    x = [flat[i*d:(i+1)*d] for i in range(k)]
    mean = [math.fsum(row[j] for row in x)/k for j in range(d)]
    y = [[row[j]-mean[j] for j in range(d)] for row in x]
    Q = [[math.fsum(row[i]*row[j] for row in y)/k for j in range(d)] for i in range(d)]
    trace = math.fsum(Q[i][i] for i in range(d))
    eig = eigenvalues(Q)
    return k*trace/2, Q, eig, [v/trace for v in eig] if trace else [None]*d


def read_events(folder):
    """Recover rc1 event times from the accepted state recorded for that tag."""
    with (folder/"events.csv").open(newline="") as source:
        events = list(csv.DictReader(source))
    if cpc.load(folder/"events.csv.meta.json")["schema_version"] == 1:
        by_tag = {int(e["k"]): e for e in events}
        with (folder/"coordinates.jsonl").open() as source:
            for line in source:
                frame = json.loads(line)
                if frame["reason"] == "event":
                    event = by_tag[frame["k"]]
                    if frame["target"] == float(event["event_time"]):
                        event["event_time"] = str(frame["time"])
    return events


def analyze(output, points=101, geometry=False):
    if not 2 <= points <= 100000:
        raise ValueError("points must be between 2 and 100000.")
    output = Path(output).resolve()
    records, identity, cfg = [], None, None
    for path in sorted(output.glob("path_*")):
        if not (path/"COMPLETE.json").is_file():
            continue
        receipt = cpc.verify_complete(path)
        current = receipt["configuration_sha256"]
        if identity is not None and identity != current:
            raise ValueError("Analysis requires one configuration per output folder.")
        if path.name != f"path_{receipt['trajectory_id']:06d}":
            raise ValueError("Trajectory directory and identity differ.")
        identity = current
        cfg = cpc.load(path/"CONFIG.json")
        events = read_events(path)
        if sorted(int(e["k"]) for e in events) != sorted(cfg["parameters"]["tags"]):
            raise ValueError("Event rows do not match the monitored subsets.")
        if any(e["event_cause"] not in cpc.VALID_CAUSES for e in events):
            raise ValueError("Completed trajectory contains an unresolved event.")
        records.append((path, receipt, events))
    if not records:
        raise ValueError("No verified completed trajectories to analyze.")
    M, T = cfg["trajectories"], cfg["parameters"]["T"]
    u = M-len(records)
    if u < 0:
        raise ValueError("More completed trajectories than intended.")
    dest = output/"analysis"
    dest.mkdir(exist_ok=True)
    with (dest/"probabilities.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["k", "t", "intended", "completed", "unresolved", "inward_count",
                         "outward_count", "Fa_lower", "Fa_upper", "Fb_lower", "Fb_upper",
                         "S_lower", "S_upper"])
        for k in cfg["parameters"]["tags"]:
            events = [e for _, _, rows in records for e in rows if int(e["k"]) == k]
            for i in range(points):
                t = T if i == points-1 else T*i/(points-1)
                ma = sum(e["event_cause"] in ("inner", "shifted_inner") and float(e["event_time"]) <= t for e in events)
                mb = sum(e["event_cause"] in ("outer", "shifted_outer") and float(e["event_time"]) <= t for e in events)
                ms = len(events)-ma-mb
                writer.writerow([k, t, M, len(records), u, ma, mb, ma/M, (ma+u)/M,
                                 mb/M, (mb+u)/M, ms/M, (ms+u)/M])
    if geometry:
        with (dest/"geometry.csv").open("w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(["trajectory_id", "k", "time", "step", "R", "Q_row_major",
                             "eigenvalues", "fractions", "coordinate_file", "line"])
            for path, receipt, events in records:
                stop = {int(e["k"]): float(e["event_time"]) for e in events}
                seen = set()
                with (path/"coordinates.jsonl").open() as source:
                    for line_number, line in enumerate(source, 1):
                        frame = json.loads(line)
                        state = (frame["step"], frame["time"])
                        if state in seen:
                            continue
                        seen.add(state)
                        if len(frame["x"]) != frame["n"]*frame["d"] or not all(math.isfinite(v) for v in frame["x"]):
                            raise ValueError("Invalid coordinate frame.")
                        for k, end in stop.items():
                            if frame["time"] > end:
                                continue
                            R, Q, eig, fractions = shape(frame["x"], k, frame["d"])
                            writer.writerow([receipt["trajectory_id"], k, frame["time"], frame["step"], R,
                                             json.dumps([v for row in Q for v in row]), json.dumps(eig),
                                             json.dumps(fractions), str((path/"coordinates.jsonl").relative_to(output)), line_number])
    cpc.write_json(dest/"PROVENANCE.json", {"release": cpc.VERSION, "configuration_sha256": identity,
                   "completed": len(records), "intended": M, "grid_points": points,
                   "geometry_requested": geometry, "analysis_sha256": cpc.sha(__file__),
                   "inputs": {str((p/"COMPLETE.json").relative_to(output)): cpc.sha(p/"COMPLETE.json") for p, _, _ in records}})
    print(f"Saved {dest}; {len(records)}/{M} completed trajectories; missing-outcome bounds retained.")
