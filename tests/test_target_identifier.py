from models.target import Target
from services.evidence_store import normalize_target_evidence


def test_real_target_object_keeps_its_identifier():
    """Use the real Target class, not a stand-in object."""
    target = Target(
        gene_id="ENSG00000130164",
        symbol="LDLR",
        name="Low-density lipoprotein receptor",
        association_score=0.82,
    )
    record = normalize_target_evidence(
        target, {}, "familial hypercholesterolemia"
    )[0]

    assert record["source_id"] == "ENSG00000130164"
    assert record["url"].endswith("/target/ENSG00000130164")
