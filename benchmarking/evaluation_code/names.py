"""names.py ID -> readable archive name, e.g. Qwen27B_NL_P1 -> Qwen3.8-27B_natural-language_run1_P1"""
import re,sys
M={'GPT':'GPT-6.2-Sol','Claude':'Claude-Sonnet-5.5','Gemini':'Gemini-4-Hydrogen','Qwen9B':'Qwen3.5-9B','Qwen27B':'Qwen3.8-27B','Qwen35B':'Qwen3.6-35B-A3B'}
def nice(i):
    if i=='pilot1_Qwen27B_NL': i='Qwen27B_NL_P1'
    m=re.fullmatch(r'(\w+?)_(NL|APP|NOMCP)_P?(\d)(_r\d+)?',i)
    if not m or m[1] not in M: return None
    return M[m[1]]+{'NL':'_natural-language_run%s_P%s'%(m[3],m[3]),'APP':'_App_run'+m[3],'NOMCP':'_no-MCP_run%s_P%s'%(m[3],m[3])}[m[2]]
if __name__=='__main__': print(nice(sys.argv[1]) or sys.argv[1])
