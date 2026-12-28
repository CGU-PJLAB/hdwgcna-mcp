import pytest
from pydantic import ValidationError
from hdwgcna_mcp_app.tool_schemas import HDWGCNAReportRequestModel, HDWGCNAStateStepRequest, TOOL_DESCRIPTIONS


def test_required_values_and_descriptions():
    with pytest.raises(ValidationError) as exc:
        HDWGCNAStateStepRequest.model_validate({"output_dir": "/out"})
    assert [e["loc"][0] for e in exc.value.errors()] == ["group_name"]
    assert HDWGCNAReportRequestModel(hdwgcna_output_dir="/out").narration_markdown is None
    assert "select_hdwgcna_soft_power" in TOOL_DESCRIPTIONS


def test_step_rejects_invalid_power():
    with pytest.raises(ValidationError):
        HDWGCNAStateStepRequest.model_validate({"output_dir":"/out","group_name":"Mono","soft_power":31})


@pytest.mark.parametrize("field", ["min_cells", "target_metacells"])
def test_metacell_counts_must_be_positive(field: str):
    with pytest.raises(ValidationError):
        HDWGCNAStateStepRequest.model_validate({
            "output_dir": "/out", "group_name": "Mono", field: 0,
        })


def test_construct_network_correlation_type_is_limited_to_supported_methods():
    base = {"output_dir": "/out", "group_name": "Mono"}
    assert HDWGCNAStateStepRequest.model_validate({**base, "cor_type": "bicor"}).cor_type == "bicor"
    with pytest.raises(ValidationError):
        HDWGCNAStateStepRequest.model_validate({**base, "cor_type": "spearman"})


def test_metacell_identity_must_be_one_of_its_grouping_columns():
    base = {"output_dir": "/out", "group_name": "Neuron", "annotation_column": "cell_type"}
    valid = HDWGCNAStateStepRequest.model_validate({**base, "group_by": ["cell_type", "Sample"], "ident_group": "Sample"})
    assert valid.ident_group == "Sample"
    with pytest.raises(ValidationError):
        HDWGCNAStateStepRequest.model_validate({**base, "group_by": ["cell_type"], "ident_group": "Sample"})
    with pytest.raises(ValidationError):
        HDWGCNAStateStepRequest.model_validate({**base, "group_by": []})
    with pytest.raises(ValidationError):
        HDWGCNAStateStepRequest.model_validate({**base, "group_by": ["Sample"], "ident_group": "Sample"})
