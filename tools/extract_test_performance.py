#!/usr/bin/env python3
"""Extract the test-phase performance from the raw GridCell task logs.

    python3 tools/extract_test_performance.py "/Volumes/train_juli/Event Data" R

After every 600 s movement run the task is started a second time, in its
Testing phase (participantData.csv says "Phase:Testing"; most of these
folders were typed with a stray "t", e.g. tA_BDC-11t_trun1t). The test shows
each of the run's 7 objects in three pictures, only one of them at the place
where the object stood, and the participant picks one: 7 questions, three
choices each, so chance is 1/3. There is no time limit.

Reads every testResultsData_*.csv under ROOT/<study>/logs_raw and writes to
OUT_DIR:

    test_phase_trials.csv  one row per question: object, answer, correct, rt
    test_phase_runs.csv    one row per test: answered, correct, rt

WHICH RUN A TEST BELONGS TO
---------------------------
The test folders' names are not reliable (run2 typed after run 1, rtun1,
rutn2t, ...), so a test is given to the movement log that was started
10-20 min before it. The movement phase lasts 10 min, every test in the data
starts 10-14 min after its run, and the run before that one started at least
24 min earlier. Subject, session and run are then read from where that
movement log is filed, by the rules the EventData files were named by: each
of the 316 EventData runs of BRACE, BRAVITY, SIRIUS and SOLIS gets the test
that followed the very log it was made from (checked 2026-12-01).

subject_id is the BIDS name where one exists. BRAVE and BRACE N-Z have no
EventData yet, so for them only `code` (the name as typed) is filled.

Left out, and printed: tests with no movement log 10-20 min before them,
tests after a run whose folder names no participant (tt_tt, test_x, ...),
and a second test after the same run (the first one is kept). Also printed:
subject/session/runs with more than one test, because the run was started
twice; run_log says which start each test followed.
"""

import argparse
import collections
import csv
import datetime
import os
import re
import statistics

STUDIES = ["BRACE", "BRAVE", "BRAVITY_CONTROL", "SIRIUS", "SOLIS"]

BRACE_SESSIONS = {"BDC-11": 1, "HDT28": 2, "HDT58": 3, "R+3": 4, "R+12": 5}
BRACE_IDS = "ABCDEFGHIKLM"  # sub-01s13 .. sub-12s13; there is no J
BRAVE_SESSIONS = {"logs_1": 1, "logs": 1, "campaign 2 logs": 1, "MRI_Logs_R4": 2, "MRI_Logs_R12": 3}
SOLIS_SESSIONS = {"BDC": 1, "R+1": 2, "R+30": 3}
PRE_POST = {"PRE": 1, "POST": 2}

# A test starts this long after the movement log of its run (in minutes).
WINDOW = (10, 20)


def start_time(filename):
    """movementEventData_DD_MM_YYYY_HH_MM_SS.csv -> datetime"""
    d, mo, y, h, mi, s = map(int, re.search(r"(\d+)_(\d+)_(\d{4})_(\d+)_(\d+)_(\d+)", filename).groups())
    return datetime.datetime(y, mo, d, h, mi, s)


def label(study, folder):
    """(code, subject_id, session, run) of the run whose movement log is in
    `folder` (a path below logs_raw), or None if the folder names nobody."""
    parts = folder.split("/")
    name = parts[-1]

    if study == "BRACE":  # BDC-11/run1/logs/A_BDC-11_run1
        m = re.match(r"([A-Z])(_|BDC)", name)
        if not m:
            return None
        code = m.group(1)
        sid = f"sub-{BRACE_IDS.index(code) + 1:02d}s13" if code in BRACE_IDS else ""
        return code, sid, BRACE_SESSIONS[parts[0]], int(parts[1][-1])

    if study == "BRAVE":
        m = re.match(r"[Pp](\d+)_", name)
        if not m:
            return None
        if parts[0].startswith("MRI_Logs"):  # MRI_Logs_R4/GridCell_v4.1/..., MRI_Logs_R12/GridCell_v5.2_Data/...
            run = int(re.search(r"GridCell_v\d\.(\d)", folder).group(1))
        elif parts[0] == "logs_1":
            run = 1
        elif parts[0] == "logs":
            run = 2
        else:  # campaign 2 logs/P13_BDC-11_run1: only the typed name has the run
            run = int(re.findall(r"[Rr]un(\d)", name)[-1])
        return f"P{int(m.group(1)):02d}", "", BRAVE_SESSIONS[parts[0]], run

    if study == "BRAVITY_CONTROL":  # PRE/run1/sub-01s15_BDC-11_run1
        m = re.match(r"sub-(\d+s15)_", name)
        if not m:
            return None
        # The run as typed, not the run folder: 15s15 POST was filed in swapped
        # folders, and its EventData follow the typed name (and the clock).
        run = int(re.findall(r"[Rr]un(\d)", name)[-1])
        return m.group(1), "sub-" + m.group(1), PRE_POST[parts[0]], run

    if study == "SIRIUS":  # 2101_PRE_grid-run1 (crew), con1_POST_grid-run3 (controls)
        m = re.match(r"(210(\d)|con(\d+))_(PRE|POST)_grid-run(\d)", name)
        if not m:
            return None
        sid = f"sub-0{m.group(2)}s06" if m.group(2) else f"sub-{int(m.group(3)):02d}c06"
        return m.group(1), sid, PRE_POST[m.group(4)], int(m.group(5))

    if study == "SOLIS":  # BDC/logs_v1.2/S1_SOLIS100_BDC_run2; R+30 counts the run in the first digit
        m = re.match(r"S(\d)", name)
        if not m:
            return None
        first, second = re.search(r"logs_v(\d)\.(\d)", folder).groups()
        run = int(first) if parts[0] == "R+30" else int(second)
        return "S" + m.group(1), f"sub-0{m.group(1)}s17", SOLIS_SESSIONS[parts[0]], run


def find_logs(root, study):
    """(start time, folder below logs_raw, file name) of the movement and test logs."""
    base = os.path.join(root, study, "logs_raw")
    movement, tests = [], []
    for dirpath, _, names in os.walk(base):
        folder = os.path.relpath(dirpath, base)
        for n in names:
            if n.startswith("movementEventData_"):
                movement.append((start_time(n), folder, n))
            elif n.startswith("testResultsData_"):
                tests.append((start_time(n), folder, n))
    return sorted(movement), sorted(tests)


def read_test(path):
    """One dict per question shown; a question left unanswered has no answer."""
    questions, pictures = [], []
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            # Picture at position: 2;Name: 55_0_45_-55_angle_60.png;Is: correct
            m = re.match(r"Picture at position: (\d);Name: (\d+)_.*;Is: (correct|incorrect)", line)
            if m:
                pictures.append(m.groups())
                continue
            # Time: 0.866;Waiting for response for question 1
            m = re.search(r"Waiting for response for question (\d+)", line)
            if m:
                correct = [p[0] for p in pictures if p[2] == "correct"]
                questions.append(dict(question=int(m.group(1)), object=pictures[0][1],
                                      correct_answer=int(correct[0]), answer="", correct="", rt=""))
                pictures = []
                continue
            # Time: 15.42;Answer given: 2 ;Correct answer: 2 ;Response Time: 14.55713
            m = re.search(r"Answer given: (\d) ;Correct answer: (\d) ;Response Time: ([\d.]+)", line)
            if m:
                q = questions[-1]
                q["answer"], q["rt"] = int(m.group(1)), float(m.group(3))
                q["correct"] = int(q["answer"] == q["correct_answer"])
    return questions


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("root", help='folder that holds the study folders, e.g. "/Volumes/train_juli/Event Data"')
    ap.add_argument("out_dir", help="where the two csv files are written")
    args = ap.parse_args()

    trials, runs, left_out = [], [], []
    for study in STUDIES:
        movement, tests = find_logs(args.root, study)
        tested = set()
        for t_start, t_folder, t_file in tests:
            test_log = f"{study}/{t_folder}/{t_file}"
            before = [m for m in movement
                      if WINDOW[0] * 60 <= (t_start - m[0]).total_seconds() <= WINDOW[1] * 60]
            if not before:
                left_out.append((test_log, "no movement log 10-20 min before it"))
                continue
            m_start, m_folder, m_file = before[-1]
            run_log = f"{study}/{m_folder}/{m_file}"
            lab = label(study, m_folder)
            if lab is None:
                left_out.append((test_log, f"run folder names nobody: {m_folder}"))
                continue
            if run_log in tested:
                left_out.append((test_log, f"second test after {run_log}"))
                continue
            tested.add(run_log)

            code, subject_id, session, run = lab
            ids = dict(study=study, code=code, subject_id=subject_id, session=session, run=run)
            questions = read_test(os.path.join(args.root, study, "logs_raw", t_folder, t_file))
            for q in questions:
                trials.append(dict(ids, **q, test_log=test_log))
            answered = [q for q in questions if q["answer"] != ""]
            rts = [q["rt"] for q in answered]
            runs.append(dict(
                ids, n_questions=len(questions), n_answered=len(answered),
                n_correct=sum(q["correct"] for q in answered),
                prop_correct=round(sum(q["correct"] for q in answered) / len(answered), 3) if answered else "",
                rt_mean=round(statistics.mean(rts), 3) if rts else "",
                rt_median=round(statistics.median(rts), 3) if rts else "",
                test_start=t_start.isoformat(" "), test_log=test_log, run_log=run_log))

    os.makedirs(args.out_dir, exist_ok=True)
    for name, rows in [("test_phase_trials.csv", trials), ("test_phase_runs.csv", runs)]:
        rows.sort(key=lambda r: (r["study"], r["code"], r["session"], r["run"], r["test_log"]))
        with open(os.path.join(args.out_dir, name), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)

    for log, why in left_out:
        print(f"left out  {log}  ({why})")
    # A run that was started twice has two movement logs, and each may have
    # its own test; run_log says which one a test followed.
    n_tests = collections.Counter((r["study"], r["code"], r["session"], r["run"]) for r in runs)
    for (study, code, session, run), n in n_tests.items():
        if n > 1:
            print(f"{n} tests for {study} {code} session {session} run {run}")
    for study in STUDIES:
        r = [x for x in runs if x["study"] == study]
        full = [x for x in r if x["n_answered"] == 7]
        print(f"{study:16s} {len(r):3d} tests, {len(full):3d} with all 7 answered, "
              f"{sum(x['n_correct'] for x in full) / (7 * len(full)):.0%} correct in those")


if __name__ == "__main__":
    main()
