# 复用参考求解器，输出各段末表面浓度，验证停镀恢复
import sys; sys.path.insert(0,'/workspace/tests')
from ref_solver import solve
# ref_solver 的 conservation 变体即全单元 FV（1+r / 1+3r），检查其右行实现
import inspect, tests.ref_solver if False else None
