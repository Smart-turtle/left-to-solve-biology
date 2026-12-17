"""Exact forward sampler for (w,k)=(3,19). Bit zero is the leftmost site."""
from base64 import b64decode
from bz2 import decompress
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json


# Offset tables, not executable code. SHA-256 is over the unpacked bytes.
DATA = (
    b"QlpoOTFBWSZTWVrTC+UAns1/i/////9wM4t/AwABAzAyj34AA4ADoCOP+GBHX3vsCVsBUqFsYJUpKKLZpTTVUNsJ"
    b"GqxAGgVWiQ2xUoghAqgStLBqVMtGTbMECIaWwLazK0taw1UBtTKJSKasaLZpLYa0NKtgoNCBCltobYtlUZMQUaCj"
    b"QaGklCqloaFDCSorTQFDQG2kCgKLU2gpSQAgqqQSAI4aGTTQ0yNDTIyDIyNDIDE0ZNAGTIxDHDQyaaGmRoaZGQZG"
    b"RoZAYmjJoAyZGIY4aGTTQ0yNDTIyDIyNDIDE0ZNAGTIxDCEpJopojUaRkYg0AyZBoAMQAAGRtT1BNSUoRpU9qj1A"
    b"NBvVNADQAAAAAAAAUkokkyEaSaNR6npPUNqbUGhoNMg0PUGjTag0A06OxQTnWd1051Ku/bvlgX293fOiN2lhLZMH"
    b"yefl8dQp0DEAjLYYs1KKyq0Z69EWsXmBmnd07JFsFO7RAizIlJwbSqzMvujvLXjIXOzcddfn5zaR5nC6FXMT4zMv"
    b"3szJOd22p7rgPXjhzU47FUpw2nBdXWUdImMkwUJotm25zm2m7Otjaayapho1TSiRe/dUmtGa2JVHlUq64CcUTlpF"
    b"tLGJGSJwqM1IVdZgtCmgrWx2hMBArtW0VEugRaGB0gysbUmY4s61Urs3OSTqpNZZRC0ozBd1rlwkH52IcUbzt9Zc"
    b"vMoiaCpPCTJNJZJtJ0qhkiH80VS4wNWD0dHnqNROpKakL0f6HDHirBkWONYrxnPCc4ztOnxWZOGUbi82DSYTVrGU"
    b"2aic2XLuIaamdOSwW1Uu7KjQTRtpwLpxEQAOI+MuauYFffKgBuNKDBNSxmQ2wVLd0xs2xSDtOaZglSKNysKBw3OI"
    b"iAqDSlE8Ps8h4t92e7zZiO0o6xZn30z9vuvBYZ7588a48d5w88ZzYeMBwZQ/R05+g3e/zGY/HIz1dLqpZ4vTLvDM"
    b"9wx11R132xUFSz94y4pJ7UhTQQShmi2gmzeozVL77834eSvrQVesOqTajMQ1VeV+5/p/n9zX5vkU/IarD7En7njs"
    b"tUhsqV+u2zLMhmCyb8bRysycVOXybCBacFCzDQIRCBbKA6RDYNIsA1LYSIJLRF8cqpr265cgAY268nQnBEoWOrXh"
    b"55RPYFgQ8HOi0Xh0jhzRKkMWLPAICdzBbe33UFPKvgIjpMGfQ3GxnD6djNZoxuNbhzmad2beFmGbwfTq8ViwPRQk"
    b"yAQkvRJGFqY1BFHhYYzqz4eCXPNM2l5ppmCCSHTENRHC5DEpgIzKsBg8Cx0yh0uGqJxJSZ2cY5m+eJzwzLmzMs83"
    b"Dy9di5Yx/b9G50+fAHfRHYex5E6PIasej0nSM9OCExgJJqGgJSZVJW2rbbwD16Sq5BheRkxGoXOZu53unesyv+4q"
    b"8fqvu+vgvfjmHyBRxm5zYLVnig8OWB4LNjZMwOXSy568YnU9Hk5s1oseO6/Zzo58f6TG97HqLhipxWGKX0/Vj7j/"
    b"+B9B8Ls8T4Nw84OmtppVKCLloGmvv+zj3R2iS90N55zy2PP7PviQHulBmkpt7sd/a8vLKoVF5nNs6ilmpHNCZqHZ"
    b"USYSAJJC0aonIr9fssiKPpBlLENUmWDGj00o6VFhk0S+aGZ6Wq8YWZUpYVkWqwazYC2qcImYhTokCuSKoBSlCsa4"
    b"VOy0potkvWph1dENSNFmTzBx2xhrUXCwwzMQVbawRoIykaqpijXbh27VYrpVjGjQ2lZliwTMrVhNqZqOTs2s1dzq"
    b"dVLqyNYmWE43M5TnOTFdsxrQcUbSkZqquahLdVHQNKZEVGHBpYhwwLCEqjkCWEtphZhw0zIti5bVJVIkUgGAqpmK"
    b"m62PsJ10xm5HCysWpp2DOVZlbESpThdN1ICUg8lULaeo3Goq2NzqnvnIzCVTZrMyVFttUGMa7pLmju4MY6yWc71r"
    b"qpPhlI/lytWoy1QfCqmRZqV5LWTIaacljAaarV6Yquye1oFDEr5JxgnFNIRHgIcxcM54tHPHJyzxZ9mfSmkDMUer"
    b"QvrbN453OR6tfa9qousrGpT11C+RGryhM28aiPiTUrtJ5h7LCbXnG1mAkw5VA0Rnk8UQg2piDkzJwlAskgYTQgYh"
    b"aHbbD3ReRGVWyhleZe6HkGyxqybDWYCvWHZGg2BtFbaWymjaVmQ3mKi2l2Qb6aTt5gjcc2JXaVTsTVNFaaPbjo+P"
    b"Vm9npU6k8hilrQhoyhlTQDWorO15HE+HCcpmOiD0dmUO+lDUoCmlD0qB5kUkHIAMQ4rSKTmNjO20UYxaUDbA6XKU"
    b"CxMHUiCtkh9MF9WbHqX2ZK59GJtGwaaW1NoZktExZNbbaljMYywsKxlVpZpZlDMarLLLLMyzSmMNLImaMbSyMqI5"
    b"KPjSQvSTVKMeL5BqaV44uVXFD5XmmxcsYtZhmKsLWFapYzISxykmlOpGgGqqevKQ4imSU1dFcPHt8PLqMSLop/N0"
    b"K5PO+2Std40KT6/nIf0UZWDAWQZpFW4uU/tn6GXqeoa016knnvO7m7nZfkKXgXV7Q+NJeBfAukTmGYcw90L0LjJV"
    b"ZIj4Fop+I951anVqPJPHnnO7ruKvMguTIGjRWmlNiR6pDQnWMxrUq+bhoy0PAvSU+ORfFSv10K97yxzMDoV/vP98"
    b"/v9S4/vnhPMWCHQrKnQvS9IBuAVXLmucCDhyeVX6mGMP0MkfT7KqsYtRqthrGw1jYaxsoaxSX3OVn+SHAaH9T+qr"
    b"N/2v+9wv5g7MB2iHolR9dN9kQ/J+MC/8/Lw/3/37F8+j/3/mMp+eSwk9KppoGASUxo2M5X8/Hbwuaju6VtHUFbAm"
    b"nbPH+rO1lJ570cR6dzWbeybGTOqrnDEyxM0Y0bNZtsg2pamistDJqba0ZMbLJsWLM0tHBIg6MzTVSQNAwEILwiTR"
    b"rI3vieFqrzG1VPIoyUzSYzVitImUMYv9ZZFeY2TMllhmrakpsvTxiuRp4MU8mmfGV6BFwQJLEx4s1jdG0k7Krs3r"
    b"l2oKTEihprVOlS5RQUUsLBNRBDCMCSwwUyDwmsSsRc1sbSo7UsJpYiQFADAQA9VVVVVaqqqBEkOg/qCOjqU8QvDR"
    b"jVIO2BYYAidPNHKimCKJqiU1NmpHCD+cL0jykZmNLMxpZmMV30rOR3OR3OKZI+rVvFyK+Q+H1tzqu+sZXkTzZlxj"
    b"lyPa+cuHaX8Rr3NuOemvc1alro9Pno69zYeD5uhylAeB7O95rYNyIOKReTwYMyeTsPBB3BQh0wpsbMvA1NTFEkkC"
    b"8BWWlgICXzge1DEB4eEnHxHOOsdPnidMd994OdaHz668pcWMTHtHiPZZparBk8zTYG0yVZHKNs1bZq2zS9pel9vt"
    b"V9BeiwxMvo4Y0xlmWZZlsL1+nlXylZh4OGMePifMT7IcdOJOOchx2pS2VHMrq51OWSCEiEiErHrir2HjeRBYZGy2"
    b"raSzK28Dgww8bqPKqNIDgDGFx6heVBEg1Rskn2lX/MHw6xerjuak6lGYTQZFtUT2qnmSvEPJLStLWZfnZLXQTkU/"
    b"Er/1fmX6P0Pk+SvTz9PZ7K9PffUPDzzyvzGfMOFrikwxTGrGrGVZfnL/krwg+x9vt+qFV9tIgeSFX5JEBDlawnLb"
    b"hQwvMQR8LhGJitQq6EAPIehU+0k8Uo8JxkvuPJ3q9C8eVevv9evGpoX0zqyBJ36X0APDivo9eTy20m98G9q8hbBe"
    b"WUwlqQlQJCVRwdwiyvZ30dXjuwc2sDIzJFIVNHLTM0isRROuRee9gHVlDC1PpKspOOPOpxhjE/2BjMymrDVWLVXs"
    b"vENJMcc1F7yC/GWxHjVCn1pyjGMo1+PsXu+SQ/Nqa1FmrZSPhPuf3Nt5t5S0V8pknDT7RH6P09/beyPovfjQaNpU"
    b"fcSHB4ElDhHTF9yfuplLqQ+9T9vwPB8nwoGWQ96v4PJ37HuvJpKNAJ6H0q5ZHz6V9Hrx7CN6lChpHSaPc03kLVS7"
    b"bQ4ai80nMWDNMEJgdqLBlNADlCUNhdNtZGWrJsGlZLtVyY0sGraxTVGTMsGXZLsVop2Kq2lfVkqL5T5Bxk75fIfK"
    b"+XsE+JXyuqnxxdXOsyHh4XO66dXNazGH7TxH56q9YQIhkSEhBZpiRlSfmrCr93168ZGqPWXTxZna+UOGZuc1DSzK"
    b"2XhOWFYTGWeRXhcnJ4NJ50dVcS12racFqNTYMjWtKTxDpFcRcKWSZi9LKpcq9S0DSGkupSuTQNVZtGwbCriS+wOJ"
    b"yPM3MEIIrwUYBQdSdh8auVxNCeuSeuol89Q+8qo+1VH3KSfv1F+RgarCzMzMz+FVaqv2UtkwP2i1+zfv4thM2Vth"
    b"pjLSAiRKMJJMEYyC6sRlH5I3ADGnFSW2ghWRE2wtEIFFIQVUkSK0q7YIqkohQhXISugRY+p8u24CchAmVIesHxpV"
    b"pkNCDX77EvRjUtUjTCrNRGai21jWisDR6yro1GdFwnUKzGEszNazNCtRYKwYWYbXu3kvO8ObNM021qKZaR5U0zjm"
    b"OSr+93ge7+HjiJnh0idxUX9MB+rB+1CdePRscKwDg0uwF8Ofb6908E+QiqokLtuYxJIanB3tcxreWQmUqSVeiCJV"
    b"PgiSO+tkXxiY+unIYqvjFD5Uyy8nD7GlaTPs1Ntqth2bGOPHh6Zzx/I8Xqz169ePGe5qxPkYtaZbbaNWGGLIYGKa"
    b"8irfBRRxpFbbRJn5/bpR5e8OaVbSqnVN9Pu8PMZoHixSuZnvXNV5NcxFo87lONaqWmK0I6HQ0KELDzPholBolaIh"
    b"kiU1D3TjFNpWNtHvbHLUwRtZtA2xK12XjXmU2IbZWbNqajK1ViwaLBiMrUZKNZGqKYFlVkK/feHuJ2O8hHzKUN5A"
    b"nxQp8d6/P6Pleh9XXVDLiIjfH+P399eoXs4Y9r2E9wqsCKsIN7dXUJkVilqyWrBevFT6sqK8vh0BOjmMTtZyWEZL"
    b"SGRedTwtjLERBQUQsMkUFVQsoBSEBCSwKUBCVUqEqy0tSYi0h7oR5lNkI9ZVHqkupGfPbpEH18JcDLZUU78GPCI7"
    b"nOBBEEMwsLIf9EUYXW5DDta4FOalrE1idoF8KaR8LJXU1LDSWJkqeVwPPzevyUr+UXTOFrK4sPKXUuw01PGprF5Z"
    b"KuzaoxMh4qW3sJTgc4uF6Xgr4sErwIGNunhznDy888q8p5PIepPhYYMmR7XK8kh7pV4+oaliK9lXyDVStVfhCl9u"
    b"Na+33aOGHDQT5kUkQPrn4j7JjoWDhw4AegX0fYRX7n7IF9znADhzn+IJ2f56v9bo87wJ6+hU+79wL7vOB+Mf2/P/"
    b"p+Xvvo/nPvGP0wRAVB+A/ahUXkcqZcRlABpDbBOnKiBpJGCX9GpmuVHmOzIoBmVRFAhKpChiUtznEiW8XdnHZnca"
    b"nYoh/dWAPnMKlKI6BATrn2+Oim4YwEI2MaCyQytJWmYLLUaoahlT6xcFqLDTBaMmof0hf3UHHhmVcY4cc6MMLSGG"
    b"jJqgxgnzILibJqYptSNVLSBgpYllJtFa2sGsTJmmwxVVbIsTJbEmiWpqbJZbWKljMSo0higiSorLqtbYMaxGxdLd"
    b"zaZ3G1cyruQDqaUwKyRshrUWiDWRclPRxag/CdbrbpY3ojHYA/hFwDwVYHwEaqXYvYXDlTU9ZHuMapNaU1Z4s1GN"
    b"Dc1sWzd8HiMQEjJCRUlXE2CEzDjMY05548asyzSyaNi1WMbQ0WrMwGQY1Wo0k+zpcY0yyzN9I6nZQMVSE9TQNKUI"
    b"lbsAekQeERBIyMvcTFEepyxJRVp4vQd77dNrZq/DfTfE04e3gxELxHiL4HEDSWaAmoFiFiYEoKpXyGRUwhJCulSO"
    b"S9cRtdCGCYfJwT3JOe8NisambUyn/O2a3/h2r796Lb7KKarCL7cg7WjmYJhyADhyrA8X1VHQhuozVeV6oeSr2pak"
    b"2RcxnExb3qcLELVWUeEkaGBOCarKVebqmQZVU2lpSnhlrBYLM1K/yiT9Kqcl8tE9KxjWtaw9CjCsL6WTERERFCcI"
    b"wgFp/dCCYkjzEU+jFFBIG2QaOpDnDBvQIcOP99ogaJJqJWqce46M0zZ4V02YZMbZLILCsLCsUx7c63ybctSUB2Pg"
    b"ODMcqXaDTB0KnswcJA48Q4Zh4ruJV8vTwVYOiJHrroBwSXs+/wTU4taTux9fLMYatvmZ1xPVWwyy0mGya6y+NpyM"
    b"jPUvTcG9wD2AAHHhE8OrmTJe434BfjgPF3u4bdD2B4es4IJZq2unJnXNDNvFiyxZ4ZBEG4lFMRo3guor8O9dRMMF"
    b"UekfxL9Y/EHnrs9z7iPTzra3o+l0ddHwjnHm4tLM/Ux6ZsMsvTWbZydmfr53c8vgrjP84Wj6vzbqb0mZu5flEtVf"
    b"OK9+35odPuL+kAgOpPlBY+fcn3tb64PS+dlt6hOvqfN9/EV73jzx959nr7+vD3evf3mMF8fPnp99ZlbPO4ljb8Rd"
    b"XhaD9drPuOn9p5w+znw+77ReOOqnJO/HPS1b8PR4L8P5HfPyt1PXjFO0gebbWRsYQ1QrbIqlBMCKMl+dkr3zrY3u"
    b"VV1buJHYCaqWq0Iw7gXaVIv5f3e8xUZDUb6vlPMa0JmqeWVTud/Uae+unt51seOZ09GTrU5lWqbG2YxjUymMeSu8"
    b"GF/kGeBl/WyLkejg8Vi8zJ5ins5YxyQVMShEqEqp8oWGxK/PHmY+Wo9aZ5tpWsFsDKxGptYyXOXTFWVZFdGDcQ4j"
    b"w5mgqiYXzIS4Y2zQHkkHNRanbApJSYkChSCAqpkVSEsx9jXYabWyS1LEjF5LI+2jZFOasYmrDKw1GGLasbKwzDLY"
    b"w0WZNM2DVNWqy7BwGotX1tqK6psKf8rJHFtWNRlV87GaWslf2JT8haoYwKsouddpWDBrFrQchDktDrkReWFV5VXi"
    b"ZGaMOA8twwGH2lxjk9DlLwWYVznGLGYZmZphmNjUZDGWMOsJMB4VhXmMZmZXsn9uvK/rSJgHVRYQgNM1QfXDgPIo"
    b"baJfSxYzLJUyX+ZXP8xD+vvHiV9opzx65mOZzOVlYvcseK5V+Xw1WMrUdQevx4cq5WD7vCH4H0P/kf5dsP8+k1f9"
    b"R/3vzQ4vhEPQQh2NFFEAREVVVQC/jWso5FwH5AMvYDKB5wHn1zixuegP/gD5wP9gOH0Effr724fQfQfodVfNsRFg"
    b"1atS/Uycn7KR04BDAaF6ASQ0pzWDJMVy0EVEzQFsaNGhdkETqOEInGgdtA6TFWGR6Mc0OpmsGuUXGVlaZkYvDCxl"
    b"mSzGMHOHIdirRbgZYZcsHMtL+XLqT2pqcxVCBEUSVETEL4whgi2XbjCxjBiLfHDt1GBiwyY12dks20Wtmk8zRVU0"
    b"FKENNzGLFQsQVzjvO68RKmwFZiWxXWlYxJwsUq/uePnh1lHeuVQTxj9Yz0cOuS1RsSooUIAdCTz5JtXOa4eVLlwa"
    b"ODF42ZKRlkMNM2YBrTYa2htQPTqh1WsNQYg0YYmyW1H1oMtWVVkqrbK2TErYm0N54BVcxHOFo4ZIFRN9vjtgHdYX"
    b"vmUlrFI7VR81DzSNlsm0EZmx7WqVfbQ7UHNtK815TUR2PdVRsRDzWxeYpVaRBU+cgN8+8X5S2wiih6kivjMC7PbQ"
    b"/JndUF76qF2qiRehTYqMyqL+jbIOpZUB3lmOGHHCSPPepVR6YlPEmolaIrIWiOBmUjJVks26Fu0DakoV0NTUNFZQ"
    b"0olYGGGUD/bgb9PE1xLQzsHGMaavxfNFB4yUdxulSQXN2kk7ILXbmpcglKlQcIXPDbtkrZxmSSKgohVgElAAkad8"
    b"hZeOha5WqFvr575Oijri7O97EGrbaMZ7uCW1LK0tFohWWJqsTEWC0y1VoMlTVE0TUwZWg1PlrWQORlVdZmtZR0sa"
    b"mWM0RgsrC1ayvdJMXzLtNhzKcE9t/Ro4YqyYEut3ndlMC7XkllFqDT89f7OSXijF81HuPgzxbFrdud0OzZFMyizI"
    b"EzCVWxH2N9o+muUX48OYZwz8aeJV4zMzM+eo6+9UsGwxWhmGKyl9s2htbFdZi2sMpa+hqUeTbbWwUjZhyi9cMBom"
    b"DHM824KIRAjhTGixsLA0VD7LCXmmbbNPBgn0888d3LDm1zMRzQ9PXBbXhrxlTzLw1tsxrbGLUYvFaAetFs8zu4o9"
    b"GGFtXo5mZ/gOHx8dnbUFTBDgRMZUIiqKiWWmtth3YzW1KHPeLhcpdEUeZQkdMyvg8nrfXLvhWqyc6Y/V3ebanHul"
    b"zxxWQZaLGmjJsqxqmtYY5qldNUjrK0xjxodsKnlViZMsphpjNNWFh/Fq5axtGp+muo0Yssw5jlTUahflMyvyHVfW"
    b"PKM8H4eFeJH4H8HPqvs+J5HUyvOnXGDIGixgtnaDLQK+x7/jxBPCemOu3WUcdjpd3LGLmVzmtZjqYRi7ZdtdBhGW"
    b"Glar4fvo0XdtU81x4Lw+weU7NC+OzcOdTlR6D9GpPItiayNGoe10WtF1qYk21NtWrFqrDML58SYbtXHZxWTtUySZ"
    b"wTlV0Wqeyimox5YD7qR81XWpTy1K2222NVjyh9CPrh+4M+BfuNflg/cyayRQ2pFD8al0/hcc41XTU4smtGYqxMqt"
    b"RciTrRFpNQFZWMsKyq1H760IcLGfq5c5mcuqtY9YzLk4cnUVe5/TlE313uox/Zsa47VTMGfZxJSc4aq6koaTRVLG"
    b"As1D2EkqrNRJtQ2EmxtUtgVdhzCVa1d3axbJK2VF2CWxBDaoOoafsWqBQ7Rstia1rSdiEuygo+GqhL0wQWwVLYkt"
    b"3PNRsrzugbAinaIhQyCgJ55h47IqKCu64OKmLijrd3YLLKGtszZYGsGsC7FdlGzLpJOc3VOq7cPwHObHmTqqNoSa"
    b"1sdK27I6bTFrUplTUMtaE1lGxPKrnnhstou1Kk7bnBdiJsVK2VaJqqGtQ1gxqobZjsffvPNv7DJQebYSrzELu98m"
    b"btEoeZ2o87zUvFAtpV5X8ZvHk+OKpfnE+onrQvIVev6fvembaVsxtLa1JrDw5w44Way8RxePF7H6793OsZqzRrTS"
    b"vzThhhqzeRRyPts/N3m94c7x4O8SaxMzI6T+9h5GNfnxRrv2CiPH373HfY4z9UOfVPzPp+Ow8RlJSsK4iWkjW757"
    b"ZR6T3vEPmL4MTAwfE+DiGBviUUfvhltVV8qv/x8QPiH0/A3pV9kV+b3wQzE0RdZAJX5H0X8N7iYn1fZzUyPrOfNT"
    b"ifHjyp5/DurpmYYfrftVJsfWFB9JFyHALnMBB6B4etB2lZN73b1apA4IEHR0nXOb7CjJ8D3A+9R+YK9fD9H3rz8a"
    b"2/DRhfp9H0+q+gfnHkhryZdFMSkxkTLpYkXK6e6nIuCt79n2PavrVJ6J+r6LjYMqtST+OQp+n4+q+BPxVZfhVcc2"
    b"bI0aF8eqffbyjhld0Sxw4HDi+H2DwHE9Ev1Ty5i5i/I/wHP5HrpZzM9PG/D7GTeSK6mg5qloFe4ve972rFnn8D2r"
    b"wfx1V+3+gH8b38fdlw5MaJoMmhxxdU0NLGFalKkqyhMBQxbWBTQzAsaCxqUwsWtVqtGLFkMlqsrWgy7HEWFpT7H8"
    b"DQYtDOZ1OjyE0mqaRYxGKw4xXLJhxzoaqzJgxmhmisaRa0FrGtEGLKaksixYL3REw9uv4t5aW3m9xjF4hNSQ8E45"
    b"4RIPAfAqfDw7xLL7edKj5mMtYvG6ThOk7WrFawzGqxmMlkVmfwl9I+THSuS+YNIXDjwYeVa0h78aYYZmZpXQJsJd"
    b"dG1yMJrVS2KmiVnsiDyIc0zNS1NTbbbLLN/B+Tw9vpWqySaWlYi4B8DRbb8nR36c/G8vpu0PvlLtSzSkLZSQZbUt"
    b"hSbCzG1qSaaxvywe6iWZ5hGsUTYQbUErDATZE233b+HnPeUhOduN3IAEVwjtgxvrY4B9PZ6RFWqNjs0Se+iu21CV"
    b"PDTYQp2qQnRGDTWqrKaaWYiu3WhFdqNo7JFdZNp2M02rayyusWJoWxA2RWYhRcv+H8dKj17uz+vTzx3bYY4Je/ji"
    b"PdBtm2okeyJolkWS2CpkmjLFSPRlqhYLlhjnFkZdY11x11VysYzUp+7B4tUyyRmbGMMzKYzVMjTDxpg6rpdNVmrB"
    b"wczOOnd3dlUEHtkVW0A2qkraKHmAu0pTYp2IuzMbJKFtCqwbNi00Kc2v3KmY56h1XShmZWJ0bVqFPdVQ2oyVJW0q"
    b"L0PNk/V6SPKzJMIeZYmZaMosrCytLRpssNBo6ld14K1SeK2yWi1WWEsbTMzaNTKZmuLTbUZYTQxXFPd47Aon1qbz"
    b"s5s3IUB7WVVS1Mlw4cCXnjba64MhJNRBUVVELASJAuCi6Vkk8yFS4ZBVqdqpwAiwoQkgniVRybbSagXKwsm1M1EV"
    b"EbGl0FrO7cixYthLYG++7fRVWznJVFqW0xGSw0MqzFbRLDMwxbDVZlWv443NXC0sJqvry7JQb50rorEyYee+U8NG"
    b"ag6tLrWk9VY4zXdHQ90evK9WIx4rzFkyXg3xhedzYPKE3zigd2MbbbatXUp61vXQkcaI9M20q+3j8byEr37aZzi+"
    b"rXRYeGVWEmGgYzFsmCZlrWpOlGErSiwWNEplNSoY1CU7BOkmROKi3VJfnpHLKhYSbVSe9dUhXAmSJWyhVtPj9PO1"
    b"421gmSlm2z3mzkbNmg2bCJTSFGpZJVTMoI62KTQmSDKL8tKvKolYUhewhXKwdBxYK9MFygmgV4HGNcLzLqqmlV+f"
    b"q8vB79nXkVpxqT+IHTnjHLu433khSq8hEsZhiLVYMspMbGWI0WzKRaM1QWYak2qJJwzLc1ozqLaKKmxLbGiJFtqJ"
    b"pSq7EgzIqbCGZTVlVGEiuqS6SR3MZtdIka1RrSqbcidqmquQcXToYtUTGJLtbUS2rSuIkXDlHGkJjGYW1TMpMpbC"
    b"apow1INKLENZEZMBOVRLaWTCQYXFAm02ClshMRVkhpFkZY0as0plMWtbSWpVoKyVFkhGbTFoZgqFiinOnVQVcBtq"
    b"VUnUgc5SYoxROUWusizOZVaK3FiUndURM1KJqFK7BYhkRqaZmQymapcoQdIlToTVkVq0mWNY1mo0GoshhC1VDVQW"
    b"QqHFFlLEtWS5AcStVYGqwaI6VQ6lMKtTQsCHVg006CV0BHGM0jUGklisUmqE6JS4xU4WVGYNhwXRYxmclc0KOKsm"
    b"KGgLqou1lYrDBpU0DZycsmZuTRrMzblXZQ4GNFrViujJTm4HWsYxGLmpMuFctJ/+LuSKcKEgtaYXyg=="
)
RAW = decompress(b64decode(DATA, validate=True))
assert sha256(RAW).hexdigest() == "9823658a6086a88c38b48dd55f9f113b3508a14a8909295c839d8af2ced07140"
N = 1 << 21
M = N - 1
A = ((1 << 22) - 1) // 3  # minimum at the even sites
B = A << 1
R = A & ((1 << 20) - 1)
SHORT = A & M
LONG = B & M
F, G = RAW[:N], RAW[N:]
assert len(F) == N and len(G) == 3072 and max(RAW) <= 2


def mask(word):
    m = min(word)
    return sum(1 << j for j, a in enumerate(word) if a == m)


def anticipate(y):
    """Choose the R offset from the ten shared nonminimum sites."""
    return int(2 in (G[1024 + 2*y], G[1024 + 2*y + 1]))


def sample(window):
    """The actual rule. The input is a sequence of 21 ordered letters."""
    assert len(window) == 21
    u = mask(window)
    if u == LONG:
        return G[1024 + mask(window[::2])]
    if u == SHORT:
        return G[mask(window[1::2])]
    if u == R:
        return anticipate(mask(window[1::2]))
    return F[u]


def rotations(x, n):
    first = x
    while True:
        yield x
        x = (x >> 1) | ((x & 1) << (n-1))
        if x == first:
            return


def charges(z):
    """Forward changes on a cyclic list. Return -1 on a backward step."""
    cost = 0
    prev = z[-1]
    for a in z:
        if prev > a + 1:
            return -1
        cost += prev <= a
        prev = a
    return cost


def ordinary():
    seen = bytearray(2*N)
    populations = {1: 0, 11: 0, 22: 0}
    mass = paid = 0
    weights = [sum(q**r for q in range(4)) for r in range(23)]
    # Every ordinary circle may be checked with a single list, except
    # those that see an exceptional 21-bit window or lose the minimum.
    for x in range(1, 2*N):
        if seen[x] or x == A or x == B:
            continue
        ring = list(rotations(x, 22))
        p = len(ring)
        populations[p] += 1
        target = (p + 2) // 3
        z = []
        variable = {}
        for a in ring:
            seen[a] = 1
            u = a & M
            if u in (0, R, SHORT, LONG):
                assert u not in variable
                variable[u] = len(z)
            z.append(F[u])
        if x == R:
            # In this orbit the adjacent LONG and R windows must be
            # checked jointly. LONG starts one position before R.
            assert p == 22 and ring[-1] == (R << 1) == LONG
            assert variable == {R: 0, LONG: 21}
            for t in range(1, 2048):
                z[21] = G[1024 + t]
                # If the first larger letter is the sole secondary
                # minimum, recomputing the short mask can do either.
                for c in (range(2) if t == 1 else [anticipate(t >> 1)]):
                    z[0] = c
                    assert charges(z) == target
        elif variable:
            # Treat every other exceptional output as completely free.
            for choices in product(range(3), repeat=len(variable)):
                for j, val in zip(variable.values(), choices):
                    z[j] = val
                assert charges(z) == target
        else:
            assert charges(z) == target
        wt = weights[22 - x.bit_count()]
        mass += p * wt
        paid += target * wt
    assert populations == {1: 1, 11: 186, 22: 190557}
    assert sum(seen) == 2*N - 3
    return mass, paid


def alternating():
    mass = paid = 0
    seen = set()
    for x in range(1, 2048):
        if x in seen:
            continue
        ring = list(rotations(x, 11))
        seen.update(ring)
        p = 2 * len(ring)
        target = (p + 2) // 3
        for hidden in range(3):
            z = []
            for t in ring:
                z += [G[1024 + t], G[t >> 1] if t != 1 else hidden]
            assert charges(z) == target
        wt = sum((3-q) * q**(11-x.bit_count()) for q in range(3))
        mass += p * wt
        paid += target * wt
    assert len(seen) == 2047
    return mass, paid


def main():
    if not __debug__:
        raise RuntimeError("Checks must be enabled")
    m, c = ordinary()
    h, d = alternating()
    assert m + h == 4**22
    primitive = {}
    bound = 0
    for p in (1, 2, 11, 22):
        primitive[p] = 4**p - sum(t for j, t in primitive.items() if p % j == 0)
        assert primitive[p] % p == 0
        bound += (primitive[p] // p) * ((p+2)//3)
    assert c + d == bound == 6397158561610
    result = str(Fraction(c + d, m + h))
    print("ordinary", m, c, "alternating", h, d)
    print(json.dumps({"interval": [result, result]}))


if __name__ == "__main__":
    main()
