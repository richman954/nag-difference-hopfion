from zipfile import ZipFile

import pytest

from nagdiff.extraction import extract_barriers_from_raw


@pytest.mark.parametrize("mode", ["strict", "heuristic", "auto"])
def test_equivalent_source_units_through_extraction(tmp_path, mode):
    (tmp_path / "MOESM13.csv").write_text(
        "label,value\n"
        "skyrmion antiskyrmion merge hopfion,2.24e-16 J\n"
        "hopfion collapse,2.24e-4 pJ\n"
    )
    (tmp_path / "MOESM16.csv").write_text("label,barrier [pJ]\nhopfion escape,2\n")
    records = extract_barriers_from_raw(tmp_path, mode)
    assert [row.barrier_pj for row in records] == pytest.approx([0.000224, 0.000224, 2], abs=0)


@pytest.mark.parametrize("mode", ["strict", "heuristic"])
@pytest.mark.parametrize(
    ("header", "cell"),
    [("value", "2.24e-4"), ("barrier (J)", "2.24e-4 pJ"),
     ("energy [J/m³]", "2.24e-4"), ("value", "2.24e-4 fJ")],
)
def test_ambiguous_or_unsupported_units_raise(tmp_path, mode, header, cell):
    (tmp_path / "MOESM16.csv").write_text(f"label,{header}\nhopfion escape,{cell}\n")
    with pytest.raises(ValueError, match="unit"):
        extract_barriers_from_raw(tmp_path, mode)


def test_headerless_keyword_table_accepts_inline_units(tmp_path):
    (tmp_path / "MOESM16.csv").write_text("hopfion escape,2.24e-16 J\n")
    records = extract_barriers_from_raw(tmp_path, "heuristic")
    assert [record.barrier_pj for record in records] == pytest.approx([0.000224], abs=0)


def test_xlsx_units_follow_each_worksheets_header(tmp_path):
    schema = "http://schemas.openxmlformats.org"
    main = f"{schema}/spreadsheetml/2006/main"
    rel = f"{schema}/officeDocument/2006/relationships"
    pkg = f"{schema}/package/2006"
    content_type = "application/vnd.openxmlformats-officedocument.spreadsheetml"
    sheets = [("J", "skyrmion antiskyrmion merge hopfion", "2.24e-16"),
              ("pJ", "hopfion collapse", "2.24e-4")]
    with ZipFile(tmp_path / "MOESM13.xlsx", "w") as book:
        book.writestr("[Content_Types].xml", f'<Types xmlns="{pkg}/content-types">'
                      '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
                      f'<Override PartName="/xl/workbook.xml" ContentType="{content_type}.sheet.main+xml"/>'
                      + "".join(f'<Override PartName="/xl/{unit}.xml" ContentType="{content_type}.worksheet+xml"/>'
                                for unit, _, _ in sheets) + '</Types>')
        book.writestr("_rels/.rels", f'<Relationships xmlns="{pkg}/relationships">'
                      f'<Relationship Id="r" Type="{rel}/officeDocument" Target="xl/workbook.xml"/></Relationships>')
        book.writestr("xl/workbook.xml", f'<workbook xmlns="{main}" xmlns:r="{rel}"><sheets>'
                      + "".join(f'<sheet name="{unit}" sheetId="{i}" r:id="{unit}"/>'
                                for i, (unit, _, _) in enumerate(sheets, start=1)) + '</sheets></workbook>')
        book.writestr("xl/_rels/workbook.xml.rels", f'<Relationships xmlns="{pkg}/relationships">'
                      + "".join(f'<Relationship Id="{unit}" Type="{rel}/worksheet" Target="{unit}.xml"/>'
                                for unit, _, _ in sheets) + '</Relationships>')
        for unit, label, value in sheets:
            book.writestr(f"xl/{unit}.xml", f'<worksheet xmlns="{main}"><sheetData>'
                          '<row r="1"><c r="A1" t="inlineStr"><is><t>process</t></is></c>'
                          f'<c r="B1" t="inlineStr"><is><t>barrier ({unit})</t></is></c></row>'
                          f'<row r="2"><c r="A2" t="inlineStr"><is><t>{label}</t></is></c>'
                          f'<c r="B2"><v>{value}</v></c></row></sheetData></worksheet>')

    records = extract_barriers_from_raw(tmp_path, mode="heuristic")
    assert [(r.sheet_name, r.row, r.column) for r in records] == [("J", 2, 2), ("pJ", 2, 2)]
    assert [r.barrier_pj for r in records] == pytest.approx([0.000224, 0.000224], abs=0)
