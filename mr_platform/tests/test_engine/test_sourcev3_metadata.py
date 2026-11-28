import pytest
from mr_analysis_mcp.data.ancestry import validate_study_traits
class Client:
 def gwas_info(self,ids):return [{'id':x,'trait':'Carpal tunnel syndrome','population':'East Asian'} for x in ids]
def test_wrong_trait_cannot_pass_correct_population():
 with pytest.raises(ValueError,match='Trait verification failed'):
  validate_study_traits(Client(),['ebi-a-GCST90018813'],['HDL-C'])
