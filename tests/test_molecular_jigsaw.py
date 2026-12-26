import hashlib, json, os, struct
import pytest
from molecular_jigsaw import engine
from molecular_jigsaw.model import EduModel, builtin_names
from molecular_jigsaw.answers import compute
from molecular_jigsaw.pieces import connectors, rule_lines
from molecular_jigsaw.cli import main, write_pack
from molecular_jigsaw.check import check

A = {n: compute(EduModel.builtin(n)) for n in builtin_names()}


def asked(n, pieces): return next(a for a in A[n]["asked"] if "+".join(a["pieces"]) == pieces)


def test_the_engine_is_the_research_code_unchanged():
    d = os.path.dirname(engine.__file__)
    for f, h in engine.ENGINE_SHA256.items():
        assert hashlib.sha256(open(os.path.join(d, f), "rb").read()).hexdigest() == h, f


def test_numbers_of_the_research_paper():
    v = A["vamp2"]; assert (v["binding_orders"]["allowed"], v["binding_orders"]["conceivable"], v["assembly_trees"]) == (252, 5040, 536)
    assert asked("vamp2", "VAMP2+SNAP25+Syntaxin-1A")["orders"] == 120 and not asked("vamp2", "VAMP2+Complexin")["can_exist"]
    e = A["eif3"]; assert (e["binding_orders"]["allowed"], e["binding_orders"]["conceivable"], e["assembly_trees"]) == (6, 24, 14)
    t = asked("eif3", "Tif34+Tif35"); assert (t["orders"], t["trees"]) == (0, 5)
    m = A["mtorc1"]; assert not m["complete_complex_forms"] and [r["trees_of_the_rest"] for r in m["removed"]] == [6, 6] and not asked("mtorc1", "mTOR+S6K1+FKBP12-rapamycin")["can_exist"]
    assert A["proteasome"]["binding_orders"]["allowed"] == 6 and A["proteasome_textbook"]["binding_orders"]["allowed"] == 1 and not asked("proteasome_textbook", "13S+beta1")["can_exist"]


def test_counting_examples():
    h = A["haemoglobin"]; assert h["assembly_trees"] == 12 and h["identical_pieces"]["trees_up_to_symmetry"] == 7 and h["loops"] == 2
    c = h["identical_pieces"]["classes"][0]; assert round(c["one_copy"] * 12) == 3 and round(c["any_copy"] * 12) == 5 and asked("haemoglobin", "beta1+beta2")["trees"] == 0
    assert A["chain4"]["assembly_trees"] == 5 and not A["chain4"]["scores_can_rank_trees"] and abs(A["chain4"]["with_scores"]["effective_number_of_trees"] - 5) < 1e-9
    assert A["ring4"]["assembly_trees"] == 10 and A["ring4"]["scores_can_rank_trees"] and A["ring4"]["with_scores"]["effective_number_of_trees"] < 10
    a = A["eif3_alphafold"]; assert (a["binding_orders"]["allowed"], a["assembly_trees"], asked("eif3_alphafold", "Tif34+Tif35")["trees"]) == (24, 57, 12)


def test_modifications():
    r = A["phosphotyrosine_rule"]; assert r["assembly_trees"] == 3 and asked("phosphotyrosine_rule", "Grb2+Sos")["trees"] == 0 and not asked("phosphotyrosine_rule", "Grb2+Sos")["can_exist"]
    b = A["phosphotyrosine"]; assert b["assembly_trees"] == 5 and asked("phosphotyrosine", "Grb2+Sos")["trees"] == 2 and b["binding_orders"]["allowed"] == 1
    assert b["removed"][0]["largest_complexes_that_still_form"] == [["EGFR"], ["Grb2", "Sos"]]
    s = A["4ebp1_switch"]; assert not s["complete_complex_forms"] and s["allowed_subcomplexes"]["number"] == 7
    assert sorted(map(tuple, s["largest_complexes"])) == [("4E-BP1", "phosphate"), ("eIF4E", "4E-BP1"), ("eIF4E", "eIF4G")]
    d = A["degron"]; assert (d["binding_orders"]["allowed"], d["binding_orders"]["conceivable"], d["assembly_trees"]) == (1, 24, 2)
    assert d["binding_orders"]["listed"] == [["IkBa", "phosphate", "E3", "ubiquitin", "proteasome"]] and d["removed"][0]["blocked_by_dependencies"] == ["E3", "ubiquitin"]


@pytest.mark.parametrize("name", builtin_names())
def test_pieces_carry_the_model_and_nothing_else(name):
    m = EduModel.builtin(name); cons = connectors(m); em = m.engine_model()
    drawn = [frozenset((c["socket"], t)) for c in cons for t in c["tabs"]]
    assert sorted(map(sorted, drawn)) == sorted(map(sorted, map(frozenset, em.interfaces)))            # every interface once, and no other connector
    assert [c["key"] for c in cons] == list(range(1, len(cons) + 1))
    for c in cons:
        if c["shared"]: assert all(tuple(sorted((p, q))) in {tuple(sorted(x)) for x in m.competitions} for i, p in enumerate(c["tabs"]) for q in c["tabs"][i + 1:])
    waits = {a for _, a in m.dependencies}; rivals = {x for c in m.competitions for x in c}
    for p in m.names:
        lines = rule_lines(m, p, cons)
        assert any(l.startswith("after") for l in lines) == (p in waits) and any(l.startswith(("or ", "never with")) for l in lines) == (p in rivals)


def test_a_network_with_loops_has_no_invented_rule():
    for n in ("haemoglobin", "eif3_alphafold", "ring4"):
        m = EduModel.builtin(n); assert m.loops() > 0 and not any(rule_lines(m, p, connectors(m)) for p in m.names)
    m = EduModel.builtin("vamp2"); cons = connectors(m)
    assert rule_lines(m, "Complexin", cons) == ["after VAMP2", "after Syntaxin-1A"] and rule_lines(m, "VAMP2", cons) == []
    site = next(c for c in connectors(EduModel.builtin("mtorc1")) if c["shared"]); assert site["socket"] == "mTOR" and site["tabs"] == ["S6K1", "FKBP12-rapamycin"]


def test_listed_orders_are_all_the_allowed_orders():
    for n in builtin_names():
        bo = A[n].get("binding_orders")
        if bo and bo["listed"] is not None: assert len(bo["listed"]) == bo["allowed"] and len({tuple(o) for o in bo["listed"]}) == bo["allowed"]


def test_pack_and_commands(tmp_path, capsys):
    out = tmp_path / "pack"; a = write_pack(EduModel.builtin("degron"), str(out))
    for f in ("student/pieces.pdf", "student/card.pdf", "student/worksheet.pdf",
              "teacher/pieces_with_rules.pdf", "teacher/card_notes.pdf", "teacher/answers.pdf", "teacher/answers.json"):
        assert (out / f).stat().st_size > 1000
    assert json.load(open(out / "teacher" / "answers.json")) == json.loads(json.dumps(a))
    t = tmp_path / "t.csv"; t.write_text("protein_a,protein_b\nA,B\nB,C\nC,A\n")
    assert main(["from-table", str(t), str(tmp_path / "ft"), "--nucleus", "A"]) == 0
    assert json.load(open(tmp_path / "ft" / "teacher" / "answers.json"))["assembly_trees"] == 3 and main(["pack", "no_such_model", str(tmp_path / "x")]) == 2
    assert check(verbose=False) == 0 and main(["list"]) == 0


def test_a_model_directory_with_rules(tmp_path):
    d = tmp_path / "m"; d.mkdir()
    (d / "interfaces.csv").write_text("protein_a,protein_b\nR,P\nP,X\nR,Y\n"); (d / "pieces.csv").write_text("name,kind,note\nP,modification,phosphate\n")
    (d / "rules.csv").write_text("rule,first,second,reason\ndependency,P|Y,X,one of them first\ncompetition,X,Y,\n"); (d / "model.json").write_text('{"nucleus": "R", "ask": ["R+P+X"], "remove": ["P"]}')
    m = EduModel.from_dir(str(d)); a = compute(m)
    assert m.kind("P") == "modification" and m.dependencies == [(("P", "Y"), "X")] and not a["complete_complex_forms"] and a["asked"][0]["can_exist"]
    assert rule_lines(m, "X", connectors(m)) == ["after one of P, Y", "never with Y"]


def test_from_a_structure_file(tmp_path):
    pytest.importorskip("Bio")
    rows = []; k = 0
    for ch, y in (("A", 0.0), ("B", 4.0), ("C", 8.0)):                       # three strands side by side: A touches B, B touches C
        for i in range(22):
            k += 1; rows.append("ATOM  %5d  CA  ALA %s%4d    %8.3f%8.3f%8.3f  1.00 20.00           C" % (k, ch, i + 1, 3.8 * i, y, 0.0))
    f = tmp_path / "three.pdb"; f.write_text("\n".join(rows) + "\nEND\n")
    assert main(["from-structure", str(f), str(tmp_path / "out"), "--names", "A=left,B=middle,C=right", "--nucleus", "middle"]) == 0
    a = json.load(open(tmp_path / "out" / "teacher" / "answers.json"))
    assert a["model"]["interfaces"] == [["left", "middle"], ["middle", "right"]] and a["binding_orders"]["allowed"] == 2 and a["assembly_trees"] == 2


def _signature(k):
    from molecular_jigsaw.accessible import _profile
    return tuple((round(x, 3), round(y, 3)) for x, y in _profile(k, True, 0.0))


def test_accessible_keys_differ_and_fit():
    from molecular_jigsaw import accessible as ac
    assert len({_signature(k) for k in range(1, 17)}) == 16 and len({ac.key_shape(k) for k in range(1, 17)}) == 16
    for k in range(1, 17):                                      # the socket is the tab, slightly larger, turned inwards
        tab = ac._profile(k, True, ac.CLEARANCE); sock = ac._profile(k, False, ac.CLEARANCE)
        assert max(y for _, y in tab) == ac.DEPTH and min(y for _, y in sock) == -(ac.DEPTH + ac.CLEARANCE)
        assert max(x for x, _ in sock) - min(x for x, _ in sock) > max(x for x, _ in tab) - min(x for x, _ in tab)


def _raises(fn, *a):
    try: fn(*a); return False
    except ValueError: return True


@pytest.mark.parametrize("name", builtin_names())
def test_accessible_outlines_and_solids(name):
    from molecular_jigsaw import accessible as ac
    import collections
    m = EduModel.builtin(name); cons = connectors(m)
    if len(cons) > 16:          # the tactile keys are sixteen; a model above that is refused, and says why
        with pytest.raises(ValueError, match="sixteen distinct keys"): ac.key_shape(len(cons))
        assert any(_raises(ac.outline, m, p, cons) for p in m.names)      # and no set can be made for it
        return
    for p in m.names:           # a nucleic acid is a band on paper, and has no square tactile piece
        if m.kind(p) == "nucleic acid":
            with pytest.raises(ValueError, match="no tactile piece yet"): ac.outline(m, p, cons)
            return
    for p in m.names:
        poly = ac.outline(m, p, cons); a = ac.area(poly); tr = ac.triangulate(poly)
        ta = sum(0.5 * abs((poly[j][0] - poly[i][0]) * (poly[k][1] - poly[i][1]) - (poly[j][1] - poly[i][1]) * (poly[k][0] - poly[i][0])) for i, j, k in tr)
        assert a > 0 and abs(a - ta) < 1e-6                     # counter-clockwise, and the triangles cover the outline exactly
        ed = collections.Counter()
        for t in ac.solid(m, p, cons):
            q = [tuple(round(x, 5) for x in v) for v in t]
            for i in range(3): ed[(q[i], q[(i + 1) % 3])] += 1
        assert all(ed.get((b, a_), 0) == n for (a_, b), n in ed.items())      # closed surfaces: the solid can be printed
        dots, bar = ac._features(m, p, cons)
        assert (bar is not None) == any(after == p for _, after in m.dependencies)
        assert 1 <= len(dots) and len(dots) == len(set(dots))


def test_accessible_pack(tmp_path):
    out = tmp_path / "p"; write_pack(EduModel.builtin("mtorc1"), str(out), accessible=True)
    acc, stu = out / "teacher" / "accessible", out / "student" / "accessible"
    for f in ("pieces_to_cut.svg", "answers.html", "key.txt"): assert (acc / f).stat().st_size > 500
    for f in ("pieces_large_print.pdf", "worksheet.html", "key.txt"): assert (stu / f).stat().st_size > 500
    assert len(list((acc / "stl").glob("*.stl"))) == 5
    key = (acc / "key.txt").read_text(); assert "Piece E: FKBP12-rapamycin, a drug." in key and "which compete for this one socket" in key and "PDB ID: 1FAP." in key
    h = (acc / "answers.html").read_text(); assert "<h2>Remove</h2>" in h and "Answer:" in h and 'lang="en"' in h


def test_pdb_labels_preserve_digits_and_letters_in_braille():
    from molecular_jigsaw import accessible as ac
    assert ac._pdb_cells("5GJR") == ["3456", "15", "56", "1245", "245", "1235"]
    assert ac._pdb_cells("5W5C") == ["3456", "15", "2456", "3456", "15", "56", "14"]
    model = EduModel.builtin("degron")
    for piece in model.pieces:
        dots = ac._pdb_dots(piece)
        assert bool(dots) == bool(piece.pdb)
        vertices = {v for tri in ac.solid(model, piece.name) for v in tri}
        for x, y in dots:
            assert (x + ac.BD / 2, y, ac.THICK + 0.6) in vertices


def test_a_pack_can_be_printed_as_solids_without_the_accessible_set(tmp_path):
    out = tmp_path / "p"; write_pack(EduModel.builtin("mtorc1"), str(out), solid=True)
    assert not (out / "teacher" / "accessible").exists()                      # the solids alone were asked for
    files = sorted((out / "teacher" / "print" / "stl").glob("*.stl")); assert len(files) == 5
    for f in files:
        b = f.read_bytes(); assert b.startswith(b"Molecular Jigsaw ")                        # binary STL, named for the piece
        n = struct.unpack("<I", b[80:84])[0]
        assert n >= 12 and len(b) == 84 + 50 * n                              # at least the faces of a prism, and no short file


def pdf_text(path):
    """The text of a PDF, where poppler is installed; otherwise the empty string, and the caller's checks
    on the words of a PDF do not run.  The checks on which files exist run everywhere."""
    import shutil, subprocess
    if shutil.which("pdftotext"):
        return subprocess.run(["pdftotext", "-layout", str(path), "-"], capture_output=True, text=True, check=True).stdout
    from pypdf import PdfReader
    return "\n".join(page.extract_text() or "" for page in PdfReader(path).pages)


def test_nothing_in_the_student_half_of_a_pack_gives_an_answer_away(tmp_path):
    import re
    out = tmp_path / "p"; model = EduModel.builtin("vamp2"); A = compute(model)
    write_pack(model, str(out), accessible=True, solid=True)
    student = sorted(p for p in (out / "student").rglob("*") if p.is_file())
    assert student and not any(p.name in ("answers.pdf", "answers.json", "answers.html", "card_notes.pdf",
                                          "spectrum.pdf", "flow.pdf", "pieces_with_rules.pdf") for p in student)
    # the counted answers themselves must not be printed on anything a class is handed
    trees, orders = str(A["assembly_trees"]), str(A["binding_orders"]["allowed"])
    for p in student:
        text = pdf_text(p) if p.suffix == ".pdf" else p.read_text(errors="ignore")
        nums = set(re.findall(r"(?<![A-Za-z0-9.])\d+(?![\d.])", text))
        assert trees not in nums and orders not in nums, (p.name, trees, orders)
        assert "after " not in text                      # which piece comes first is what they must find
    # and the teacher's half holds them
    assert trees in pdf_text(out / "teacher" / "answers.pdf")


def test_the_flow_of_constructions_is_conserved_and_a_tangle_is_refused(tmp_path):
    from molecular_jigsaw.flow import flow_graph, write_flow
    m = EduModel.builtin("vamp2"); g = flow_graph(m)
    assert g["total"] == 252 and len(g["states"]) == 40 and len(g["edges"]) == 96
    for col in g["layers"]: assert abs(sum(g["states"][s] for s in col) - 1.0) < 1e-12        # every column sums to one
    for s in g["states"]:                                                                     # what enters, leaves
        i = sum(f for (a, b), f in g["edges"].items() if b == s); o = sum(f for (a, b), f in g["edges"].items() if a == s)
        if i and o: assert abs(i - o) < 1e-12 and abs(i - g["states"][s]) < 1e-12
    write_flow(m, str(tmp_path / "f.pdf"), g); assert (tmp_path / "f.pdf").stat().st_size > 5000
    with pytest.raises(ValueError, match="too many to draw"): write_flow(EduModel.builtin("u1_snrnp"), str(tmp_path / "u.pdf"))


def test_the_sheets_grow_with_the_stage_and_each_stage_keeps_the_one_before(tmp_path):
    from molecular_jigsaw.sheets import _tasks
    model = EduModel.builtin("haemoglobin"); A = compute(model)
    stages = {s: _tasks(model, A, s) for s in (1, 2, 3, 4)}
    for s in (2, 3, 4):
        assert stages[s][:len(stages[s - 1])] == stages[s - 1] or set(stages[s - 1]) <= set(stages[s])
        assert len(stages[s]) >= len(stages[s - 1])
    assert len(stages[4]) > len(stages[1])                                    # the progression goes somewhere
    assert {k for k, _, _ in stages[1]} == {"Build", "Discuss"}               # counting, and what is left out
    assert "Predict" in {k for k, _, _ in stages[2]}                          # what the evidence forbids
    assert "Remove" in {k for k, _, _ in stages[3]}                           # what a perturbation changes
    assert _tasks(model, A) == stages[4]                                      # the whole sheet by default
    with pytest.raises(ValueError, match="stage is 1, 2, 3 or 4"):
        _tasks(model, A, 5)


def test_an_early_stage_leaves_out_the_sheet_that_checks_a_sampler(tmp_path):
    one, four = tmp_path / "s1", tmp_path / "s4"
    write_pack(EduModel.builtin("vamp2"), str(one), stage=1)
    write_pack(EduModel.builtin("vamp2"), str(four), stage=4)
    assert not (one / "teacher" / "spectrum.pdf").exists() and (four / "teacher" / "spectrum.pdf").exists()
    assert not (one / "teacher" / "flow.pdf").exists() and (four / "teacher" / "flow.pdf").exists()
    assert (one / "student" / "worksheet.pdf").stat().st_size < (four / "student" / "worksheet.pdf").stat().st_size
    for d in (one, four):                                                     # the key always matches its sheet
        assert (d / "teacher" / "answers.pdf").exists() and (d / "student" / "worksheet.pdf").exists()


NS3MF = "{http://schemas.microsoft.com/3dmanufacturing/core/2015/02}"


def _plate(path, bed):
    """The pieces of a 3MF plate, as (name, x0, y0, x1, y1) in millimetres on the bed."""
    import xml.etree.ElementTree as ET, zipfile
    z = zipfile.ZipFile(path)
    assert "[Content_Types].xml" in z.namelist() and "_rels/.rels" in z.namelist()
    r = ET.fromstring(z.read("3D/3dmodel.model"))
    assert r.get("unit") == "millimeter"                                  # a slicer must not have to be told
    objs, items = r.findall(NS3MF + "resources/" + NS3MF + "object"), r.findall(NS3MF + "build/" + NS3MF + "item")
    assert len(objs) == len(items) and objs
    out = []
    for o, i in zip(objs, items):
        vs = o.findall(NS3MF + "mesh/" + NS3MF + "vertices/" + NS3MF + "vertex")
        ts = o.findall(NS3MF + "mesh/" + NS3MF + "triangles/" + NS3MF + "triangle")
        assert ts and all(int(t.get(k)) < len(vs) for t in ts for k in ("v1", "v2", "v3"))
        dx, dy = (float(v) for v in i.get("transform").split()[9:11])
        xs = [float(v.get("x")) + dx for v in vs]; ys = [float(v.get("y")) + dy for v in vs]
        assert 0 <= min(xs) and 0 <= min(ys) and max(xs) <= bed[0] and max(ys) <= bed[1]
        out.append((o.get("name"), min(xs), min(ys), max(xs), max(ys)))
    return out


def test_a_plate_holds_every_piece_without_two_of_them_touching(tmp_path):
    out = tmp_path / "p"; model = EduModel.builtin("vamp2")
    write_pack(model, str(out), solid=True)
    plates = sorted((out / "teacher" / "print").glob("plate_*.3mf")); assert len(plates) == 1
    placed = _plate(plates[0], (220.0, 220.0))
    assert sorted(n for n, *_ in placed) == sorted(model.names)            # the whole set, once each
    for i, a in enumerate(placed):                                         # nothing overlaps
        for b in placed[i + 1:]:
            assert a[3] <= b[1] or b[3] <= a[1] or a[4] <= b[2] or b[4] <= a[2], (a[0], b[0])
    notes = (out / "teacher" / "print" / "PRINTING.md").read_text()
    assert "0.25 mm wider than its tab" in notes and "no profile is shipped" in notes.lower()
    assert len(list((out / "teacher" / "print" / "stl").glob("*.stl"))) == len(model.names)


def test_a_smaller_bed_gives_more_plates_and_an_impossible_one_is_refused(tmp_path):
    from molecular_jigsaw.plate import arrange, write_plates
    model = EduModel.builtin("vamp2")
    assert len(write_plates(model, str(tmp_path / "small"), bed=(120.0, 120.0))) > \
           len(write_plates(model, str(tmp_path / "big"), bed=(220.0, 220.0)))
    with pytest.raises(ValueError, match="does not fit"):
        arrange([("huge piece", 300.0, 20.0)], bed=(220.0, 220.0))


def test_hypotheses_are_rejected_by_what_is_observed(tmp_path):
    from molecular_jigsaw.hypotheses import compare, load_set, write_hypotheses, builtin_sets
    R = {}
    for n in builtin_sets():
        hyp, obs, ev, title, bg = load_set(n); R[n] = (hyp, compare(hyp, obs, ev, title, bg))
    g = R["grb2_recruitment"][1]; assert [h["survives"] for h in g["hypotheses"]] == [False, True] and g["hypotheses"][0]["rejected_by"] == ["Grb2 + Sos"]
    p = R["proteasome_order"][1]; assert [h["allowed"] for h in p["hypotheses"]] == [0, 2] and "beta6" in p["hypotheses"][0]["observations"][0]["why"]
    e = R["eif3_interfaces"][1]; assert [h["survives"] for h in e["hypotheses"]] == [True, True, False] and e["hypotheses"][2]["rejected_by"] == ["Tif34 + Tif35"]
    nx = e["next_experiment"][0]; assert nx["allowed_only_by_the_first"] == [] and ["Prt1", "Tif35"] in nx["allowed_only_by_the_second"]
    out = tmp_path / "h"; write_hypotheses(*R["eif3_interfaces"], str(out))
    for f in ("hypotheses.pdf", "hypotheses_answers.pdf", "hypotheses.html", "hypotheses.json"): assert (out / f).stat().st_size > 500
    assert main(["hypotheses", "custom", str(tmp_path / "c"), "--model", "proteasome", "--model", "proteasome_textbook", "--observed", "13S+beta1"]) == 0
    assert json.load(open(tmp_path / "c" / "hypotheses.json"))["surviving"] == ["The proteasome core: several observed intermediates"]
    assert main(["hypotheses", "custom", str(tmp_path / "d"), "--model", "eif3"]) == 2


def test_the_spectrum_of_constructions_is_exact_and_the_simple_sampler_is_biased(tmp_path):
    from molecular_jigsaw.spectrum import check_flow_policy, effective_number, order_spectrum, write_spectrum
    e = order_spectrum(EduModel.load("eif3"))
    assert e["total"] == 6 and e["nucleus"] == "Prt1" and not e["abundance"]
    assert abs(sum(w for _, w, _ in e["orders"]) - 1) < 1e-12 and abs(sum(v for _, _, v in e["orders"]) - 1) < 1e-12
    # weighting the next state by its completions spreads the probability evenly over the six constructions
    assert all(abs(w - 1 / 6) < 1e-12 for _, w, _ in e["orders"])
    # choosing evenly among the pieces that can be added does not: two orders get a quarter each, four an eighth
    assert sorted(round(v, 6) for _, _, v in e["orders"]) == [0.125, 0.125, 0.125, 0.125, 0.25, 0.25]
    assert e["orders"][0][0][0] == "Prt1" and len(e["orders"][0][0]) == 5
    assert abs(e["effective_wanted"] - 6) < 1e-9 and 5.6 < e["effective_naive"] < 5.7

    v = order_spectrum(EduModel.load("vamp2"))
    assert v["total"] == 252 and abs(v["effective_wanted"] - 252) < 1e-9 and 124 < v["effective_naive"] < 125
    assert max(x for _, _, x in v["orders"]) / (1 / 252) > 6        # one construction visited six times too often

    # a model whose states all offer the same number of moves: the two distributions agree
    p = order_spectrum(EduModel.load("proteasome"))
    assert abs(p["effective_naive"] - p["effective_wanted"]) < 1e-9

    f = check_flow_policy(EduModel.load("vamp2"))
    assert f["orders"] == 252 and f["largest_difference"] < 1e-12 and f["naive_is_different"]
    assert abs(effective_number([0.5, 0.5]) - 2) < 1e-12 and abs(effective_number([1.0]) - 1) < 1e-12

    out = tmp_path / "spectrum.pdf"
    write_spectrum(EduModel.load("eif3"), str(out)); assert out.stat().st_size > 2000
    assert main(["spectrum", "vamp2", str(tmp_path / "v.pdf")]) == 0 and (tmp_path / "v.pdf").stat().st_size > 2000
    assert main(["spectrum", "haemoglobin", str(tmp_path / "h.pdf")]) == 2        # no nucleus, no spectrum


def test_the_colouring_cannot_separate_two_models_that_assemble_differently(tmp_path):
    from molecular_jigsaw.wl import colours_agree, refine, write_wl
    a, b = EduModel.load("ring6"), EduModel.load("two_triangles")
    for m in (a, b):
        h = refine(m)
        assert h[0] == {x: 1 for x in m.names} and len(set(h[-1].values())) == 1    # nothing ever separates
    same, ca, cb = colours_agree(a, b)
    assert same and ca == cb == {1: 6}
    A, B = compute(a), compute(b)                                   # the exact calculation separates them at once
    assert A["complete_complex_forms"] and A["assembly_trees"] == 126 and A["binding_orders"]["allowed"] == 16
    assert not B["complete_complex_forms"] and B["assembly_trees"] == 0
    assert "no interface connects" in B["why_not"]
    e = refine(EduModel.load("eif3"))                                # a model the refinement does separate
    assert [len(set(c.values())) for c in e] == [1, 2, 3, 3]
    out = tmp_path / "wl.pdf"; write_wl(a, str(out), b, A, B); assert out.stat().st_size > 2000
    assert main(["wl", "ring6", str(tmp_path / "c.pdf"), "--against", "two_triangles"]) == 0


def test_the_support_of_a_subcomplex_divides_exactly_between_the_interfaces(tmp_path):
    from molecular_jigsaw.shapley import interface_shapley, sampled_shapley, write_shapley
    h = interface_shapley(EduModel.load("haemoglobin"))
    assert h["sets"] == 32 and h["subcomplex"] == ["alpha1", "beta1"] and abs(h["support"] - 0.25) < 1e-12
    assert abs(sum(h["value"].values()) - h["support"]) < 1e-9          # the parts add up to the whole
    assert h["ranked"][0][0] == ("alpha1", "beta1") and h["ranked"][0][1] > 0.17
    assert h["ranked"][-1][1] < 0                                       # an interface can take weight away
    # every interface of a tree is needed, so a model without a loop divides the support evenly
    e = interface_shapley(EduModel.load("eif3"))
    assert len({round(v, 9) for v in e["value"].values()}) == 1
    # a set of interfaces that cannot build the complete complex is worth nothing, not nan
    v = interface_shapley(EduModel.load("vamp2"))
    assert v["sets"] == 1024 and abs(sum(v["value"].values()) - v["support"]) < 1e-9
    s = sampled_shapley(EduModel.load("haemoglobin"), draws=20, seed=1)
    assert max(abs(s[k] - x) for k, x in h["value"].items()) > 0.005    # the estimate is visibly off
    out = tmp_path / "s.pdf"; write_shapley(EduModel.load("haemoglobin"), str(out), h, s, 20)
    assert out.stat().st_size > 2000
    assert main(["shapley", "ring4", str(tmp_path / "r.pdf"), "--subcomplex", "A+B", "--draws", "0"]) == 0


def _two_chains(path, site_in=20, site_out=2):
    """Two runs of CA atoms, shifted so that only the end of one meets the start of the other."""
    rows, n = [], 0
    for chain, shift in (("A", 0.0), ("B", 60.0)):
        for i in range(1, 25):
            name = "ALA"
            if chain == "A":
                name = "THR" if i == site_in else ("SER" if i == site_out else "ALA")
            n += 1
            rows.append("ATOM  %5d  CA  %3s %s%4d    %8.3f%8.3f%8.3f  1.00 20.00           C"
                        % (n, name, chain, i, 3.8 * i + shift, 0.0 if chain == "A" else 4.2, 0.0))
    path.write_text("\n".join(rows) + "\nTER\nEND\n")
    return str(path)


def test_predicted_sites_become_two_rival_models_for_the_observations_to_decide(tmp_path):
    from molecular_jigsaw.hypotheses import compare
    from molecular_jigsaw.kinome import place_sites, read_sites, write_rival_models
    pdb = _two_chains(tmp_path / "pair.pdb")
    sites = tmp_path / "sites.csv"
    sites.write_text("chain,residue,kinase,probability,trust\n"
                     "A,20,KinaseX,0.81,High\nA,2,KinaseY,0.22,Very Low\n")
    pl = place_sites(pdb, read_sites(str(sites)), names={"A": "Substrate", "B": "Partner"})
    assert pl["interfaces"] == [("Substrate", "Partner")]
    assert [x["residue_name"] for x in pl["placed"]] == ["Thr", "Ser"]
    assert len(pl["regulated"]) == 1 and pl["regulated"][0]["site"]["kinase"] == "KinaseX"
    assert len(pl["elsewhere"]) == 1 and pl["elsewhere"][0]["site"]["kinase"] == "KinaseY"

    # a site on a residue that takes no phosphate means the two numberings differ: an error, not a warning
    bad = tmp_path / "bad.csv"; bad.write_text("chain,residue,kinase\nA,19,KinaseX\n")
    with pytest.raises(ValueError) as e:
        place_sites(pdb, read_sites(str(bad)))
    assert "numbering" in str(e.value)
    far = tmp_path / "far.csv"; far.write_text("chain,residue,kinase\nA,2,KinaseY\n")
    with pytest.raises(ValueError):
        write_rival_models(place_sites(pdb, read_sites(str(far))), str(tmp_path / "none"))

    made = write_rival_models(pl, str(tmp_path / "rivals"), nucleus="Substrate")
    ms = {k: EduModel.from_dir(v) for k, v in made.items()}
    A = {k: compute(m) for k, m in ms.items()}
    assert A["opens"]["complete_complex_forms"] and A["opens"]["assembly_trees"] == 1
    assert not A["closes"]["complete_complex_forms"]
    # the two differ in what they allow, so an observed complex chooses between them
    hyp = [(k, m) for k, m in ms.items()]
    assert compare(hyp, [("Substrate", "Partner")])["surviving"] == ["closes"]
    assert compare(hyp, [("Substrate", "Partner", "phosphate")])["surviving"] == ["opens"]
    assert main(["kinome", pdb, str(sites), str(tmp_path / "cli"), "--names", "A=Substrate,B=Partner"]) == 0


def _predicted_pair(tmp_path, plddt_a=92.0, plddt_b=61.0):
    """Two chains that touch over their ends, with pLDDT in the B-factor column as a predictor writes it."""
    rows, n, tokens = [], 0, []
    for chain, shift, pl in (("A", 0.0, plddt_a), ("B", 60.0, plddt_b)):
        for i in range(1, 25):
            n += 1
            tokens.append((chain, i))
            rows.append("ATOM  %5d  CA  ALA %s%4d    %8.3f%8.3f%8.3f  1.00 %5.2f           C"
                        % (n, chain, i, 3.8 * i + shift, 0.0 if chain == "A" else 4.2, 0.0, pl))
    pdb = tmp_path / "pred.pdb"
    pdb.write_text("\n".join(rows) + "\nTER\nEND\n")
    # a PAE that is small within each chain and larger between them
    m = [[2.0 if a[0] == b[0] else 9.5 for b in tokens] for a in tokens]
    j = tmp_path / "pae.json"
    j.write_text(json.dumps({"pae": m, "token_chain_ids": [c for c, _ in tokens],
                             "token_res_ids": [i for _, i in tokens]}))
    return str(pdb), str(j)


def test_a_predicted_complex_keeps_its_confidence_out_of_the_score(tmp_path):
    from molecular_jigsaw.prediction import interface_confidence, read_pae, write_predicted_model
    pdb, pae = _predicted_pair(tmp_path)
    with pytest.raises(ValueError) as guard:            # a file that does not declare pLDDT is refused
        interface_confidence(pdb, read_pae(pae))
    assert "crystallographic B-factors" in str(guard.value)
    rows = interface_confidence(pdb, read_pae(pae), names={"A": "Alpha", "B": "Beta"}, bfactor_is_plddt=True)
    assert len(rows) == 1 and rows[0]["pieces"] == ("Alpha", "Beta")
    assert abs(rows[0]["plddt"][0] - 92.0) < 1e-6 and abs(rows[0]["plddt"][1] - 61.0) < 1e-6
    assert abs(rows[0]["pae"][0] - 9.5) < 1e-6 and abs(rows[0]["pae"][1] - 9.5) < 1e-6

    out, _ = write_predicted_model(pdb, str(tmp_path / "m"), read_pae(pae), names={"A": "Alpha", "B": "Beta"},
                                   bfactor_is_plddt=True)
    text = (tmp_path / "m" / "interfaces.csv").read_text()
    assert "score" not in text.splitlines()[0]          # confidence is not a strength, so it is not a score
    assert "mean pLDDT 92.0 and 61.0" in text and "mean PAE 9.5" in text
    m = EduModel.from_dir(out)
    assert compute(m)["complete_complex_forms"] and not m.scores

    # it goes into the score column only when asked, and then the source says so
    out2, _ = write_predicted_model(pdb, str(tmp_path / "m2"), read_pae(pae), score_from="plddt",
                                    bfactor_is_plddt=True)
    text2 = (tmp_path / "m2" / "interfaces.csv").read_text()
    assert "score" in text2.splitlines()[0] and "not a strength" in text2
    assert EduModel.from_dir(out2).scores

    # a prediction of a single chain has no interface to read, and says so
    one = tmp_path / "one.pdb"
    one.write_text("\n".join("ATOM  %5d  CA  ALA A%4d    %8.3f   0.000   0.000  1.00 80.00           C"
                             % (i, i, 3.8 * i) for i in range(1, 25)) + "\nTER\nEND\n")
    with pytest.raises(ValueError) as e:
        interface_confidence(str(one), bfactor_is_plddt=True)
    assert "no two chains touch" in str(e.value)
    assert main(["from-prediction", pdb, str(tmp_path / "cli"), "--pae", pae,
                 "--names", "A=Alpha,B=Beta", "--bfactor-is-plddt"]) == 0
    # a deposited entry is refused by the command, not silently misread
    assert main(["from-prediction", pdb, str(tmp_path / "cli2"), "--pae", pae]) == 2


def test_citrate_synthase_taken_apart():
    h, big = A["citrate_synthase_hexamer"], A["citrate_synthase_18mer"]
    assert h["assembly_trees"] == 3 and h["identical_pieces"]["trees_up_to_symmetry"] == 1
    assert h["last_join"] == [dict(smaller_part=1, cuts=3, trees=3, of_trees=3)]       # a dimer leaves, a tetramer stays: one cut
    assert big["assembly_trees"] == 29472 and big["loops"] == 4 and big["allowed_subcomplexes"]["number"] == 149
    lj = big["last_join"]
    assert [r["smaller_part"] for r in lj] == [1, 2, 3, 4] and all(r["cuts"] == 9 for r in lj)   # even numbers of chains only
    assert [r["trees"] for r in lj] == [22596, 3396, 2001, 1479] and sum(r["trees"] for r in lj) == 29472
    assert asked("citrate_synthase_18mer", "A1+A2+A3")["trees"] == 3147
    assert "last_join" not in A["haemoglobin"]                                          # asked only where the model says so


def test_take_apart_is_a_third_stage_task(tmp_path):
    from molecular_jigsaw.sheets import _tasks
    m = EduModel.builtin("citrate_synthase_18mer"); a = A["citrate_synthase_18mer"]
    assert not any(k == "Take apart" for k, q, s in _tasks(m, a, stage=2))
    t = [(q, s) for k, q, s in _tasks(m, a, stage=3) if k == "Take apart"]
    assert len(t) == 1 and "22596 of 29472 ways (77%)" in t[0][1]
    write_pack(m, str(tmp_path), stage=3)
    assert "22596" not in pdf_text(str(tmp_path / "student" / "worksheet.pdf")) + pdf_text(str(tmp_path / "student" / "card.pdf"))


def test_pdb_code_is_printed_on_the_piece(tmp_path):
    m = EduModel.builtin("vamp2"); code = {q.name: q.pdb for q in m.pieces}
    assert code["VAMP2"] == "1KIL" and code["Syt-1"] == "5W5C" and code["Munc18-1"] == "3C98" and code["SNCA"] == ""
    write_pack(m, str(tmp_path), stage=1)
    text = pdf_text(str(tmp_path / "student" / "pieces.pdf"))
    if text: assert text.count("PDB 1KIL") == 4 and "PDB 5W5C" in text and "PDB 3C98" in text
    d = tmp_path / "bad"; d.mkdir()
    (d / "interfaces.csv").write_text("protein_a,protein_b\nA,B\n"); (d / "pieces.csv").write_text("name,kind,note,pdb\nA,protein,,haemoglobin\nB,protein,,\n")
    with pytest.raises(ValueError, match="PDB code"): EduModel.from_dir(str(d))


def test_u1_structural_provenance_matches_subcomplexes():
    pieces = {p.name:p.pdb for p in EduModel.builtin("u1_snrnp").pieces}
    assert pieces["U1 snRNA"] == pieces["SmB"] == pieces["U1-C"] == "4PJO"
    assert pieces["U1-A"] == pieces["U1-70K"] == pieces["stem-loop I"] == pieces["stem-loop II"] == "4PKD"
    import csv
    from pathlib import Path
    model_dir = Path(__import__("molecular_jigsaw").__file__).parent / "models" / "u1_snrnp"
    with (model_dir / "interfaces.csv").open() as fh:
        for row in csv.DictReader(fh):
            if row["protein_a"] == "stem-loop II" or row["protein_b"] in ("U1-A", "stem-loop II"):
                assert "4PKD" in row["source"] and "4PJO" not in row["source"]
